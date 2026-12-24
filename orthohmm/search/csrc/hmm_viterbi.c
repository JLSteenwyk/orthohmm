/*
 * C/OpenMP banded 3-state profile HMM Viterbi.
 *
 * Extends ClustKIT's sw_align.c pattern from 2-state (H, E) to
 * 3-state (M, I, D) HMM Viterbi with:
 *   - Pre-allocated thread-local workspace
 *   - Row-toggled DP (2 rows per state)
 *   - Band centering with proportional diagonal mapping
 *   - OpenMP dynamic scheduling over pairs
 *
 * Build:
 *   gcc -O3 -march=native -fopenmp -shared -fPIC -o hmm_viterbi.so hmm_viterbi.c
 */

#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <limits.h>
#include <omp.h>

#if defined(__AVX2__)
#  include <immintrin.h>
#  define HMM_HAVE_AVX2 1
#else
#  define HMM_HAVE_AVX2 0
#endif

void hmm_set_num_threads(int32_t n) {
    omp_set_num_threads(n);
}

int32_t hmm_have_avx2(void) {
    return HMM_HAVE_AVX2;
}

#define NEG_INF (-1000000)

#if defined(__AVX512VBMI__) && defined(__AVX512VL__) && defined(__AVX512BW__) && !defined(HMM_DISABLE_VBMI)
#define HMM_VBMI_LOOKUP 1
#else
#define HMM_VBMI_LOOKUP 0
#endif

#if HMM_VBMI_LOOKUP && !defined(HMM_DISABLE_BATCH16)
#define HMM_BATCH16 1
#else
#define HMM_BATCH16 0
#endif

#if HMM_BATCH16 && !defined(HMM_DISABLE_BATCH32)
#define HMM_BATCH32 1
#else
#define HMM_BATCH32 0
#endif

/* Maximum compiled width, not the number of active lanes in every call. */
int32_t hmm_multipair_width(void) {
    if (HMM_BATCH32) return 64;
    if (HMM_BATCH16 || (HMM_HAVE_AVX2 && !HMM_VBMI_LOOKUP)) return 16;
    return HMM_HAVE_AVX2 ? 8 : 1;
}

static inline int32_t max3(int32_t a, int32_t b, int32_t c) {
    int32_t m = a;
    if (b > m) m = b;
    if (c > m) m = c;
    return m;
}

static inline int32_t max2(int32_t a, int32_t b) {
    return a > b ? a : b;
}

/* ─── Single-pair banded 3-state Viterbi ────────────────────────── */

static int32_t hmm_viterbi_one(
    const int8_t*   match_emit,     /* (prof_len, 20) row-major */
    const int8_t*   insert_emit,    /* (20,) */
    const int32_t*  transitions,    /* (7,): MM MI MD IM II DM DD */
    int32_t         prof_len,
    const uint8_t*  target_seq,
    int32_t         target_len,
    int32_t         band_width,
    int32_t         xdrop,          /* early-termination drop threshold; 0 disables */
    /* workspace: caller provides pre-allocated arrays of size (cols) */
    int32_t*        Mp,  int32_t*  Mc,
    int32_t*        Ip,  int32_t*  Ic,
    int32_t*        Dp,  int32_t*  Dc
) {
    const int32_t t_mm = transitions[0];
    const int32_t t_mi = transitions[1];
    const int32_t t_md = transitions[2];
    const int32_t t_im = transitions[3];
    const int32_t t_ii = transitions[4];
    const int32_t t_dm = transitions[5];
    const int32_t t_dd = transitions[6];

    int32_t L = prof_len;
    int32_t T = target_len;
    int32_t cols = T + 1;

    if (L == 0 || T == 0) return 0;

    int32_t bw = band_width;
    int32_t max_dim = L > T ? L : T;
    if (bw <= 0 || max_dim <= 50) bw = max_dim;

    /* Initialize rows */
    for (int32_t j = 0; j < cols; j++) {
        Mp[j] = NEG_INF; Mc[j] = NEG_INF;
        Ip[j] = NEG_INF; Ic[j] = NEG_INF;
        Dp[j] = NEG_INF; Dc[j] = NEG_INF;
    }

    int32_t max_score = 0;  /* local alignment: can start from 0 */
    int32_t last_max_update = 0;

    for (int32_t i = 1; i <= L; i++) {
        /* X-drop: if we haven't improved max_score for more than xdrop-worth
         * of rows and we're already past i=20, bail out. This is a correctness-
         * preserving heuristic: we may miss hits whose best alignment starts
         * late in the profile, but in practice hits that eventually beat the
         * running max must stay within xdrop of it throughout.                 */
        if (xdrop > 0 && max_score > 0 && i > 20 &&
            (i - last_max_update) > 30) {
            break;
        }
        /* Band bounds: proportional diagonal mapping */
        int32_t j_center = (int32_t)(((int64_t)i * T) / L);
        int32_t j_lo = j_center - bw;
        int32_t j_hi = T - j_center < bw ? T : j_center + bw;
        if (j_lo < 1) j_lo = 1;

        /* Clear current row borders */
        for (int32_t j = j_lo - 1; j <= j_hi + 1 && j < cols; j++) {
            if (j >= 0) {
                Mc[j] = NEG_INF;
                Ic[j] = NEG_INF;
                Dc[j] = NEG_INF;
            }
        }

        const int8_t* emit_row = match_emit + (i - 1) * 20;

        for (int32_t j = j_lo; j <= j_hi; j++) {
            uint8_t t_aa = target_seq[j - 1];
            int32_t m_emit = (t_aa < 20) ? (int32_t)emit_row[t_aa] : 0;
            int32_t i_emit = (t_aa < 20) ? (int32_t)insert_emit[t_aa] : -1;

            /* V_M(i,j) = emit + max(V_M(i-1,j-1)+t_mm, V_I(i-1,j-1)+t_im, V_D(i-1,j-1)+t_dm, 0) */
            int32_t best_m = 0;  /* local: can start fresh */
            int32_t v;
            v = Mp[j-1] + t_mm; if (v > best_m) best_m = v;
            v = Ip[j-1] + t_im; if (v > best_m) best_m = v;
            v = Dp[j-1] + t_dm; if (v > best_m) best_m = v;
            Mc[j] = best_m + m_emit;

            /* V_I(i,j) = emit + max(V_M(i,j-1)+t_mi, V_I(i,j-1)+t_ii) */
            int32_t best_i = NEG_INF;
            v = Mc[j-1] + t_mi; if (v > best_i) best_i = v;
            v = Ic[j-1] + t_ii; if (v > best_i) best_i = v;
            Ic[j] = (best_i > NEG_INF / 2) ? best_i + i_emit : NEG_INF;

            /* V_D(i,j) = max(V_M(i-1,j)+t_md, V_D(i-1,j)+t_dd) */
            Dc[j] = max2(Mp[j] + t_md, Dp[j] + t_dd);

            if (Mc[j] > max_score) { max_score = Mc[j]; last_max_update = i; }
        }

        /* Swap rows */
        int32_t* tmp;
        tmp = Mp; Mp = Mc; Mc = tmp;
        tmp = Ip; Ip = Ic; Ic = tmp;
        tmp = Dp; Dp = Dc; Dc = tmp;
    }

    return max_score;
}


/* ─── AVX2 single-pair kernel ───────────────────────────────────── */

#if HMM_HAVE_AVX2

/* Split inner j-loop into two passes:
 *   Pass 1 (SIMD): compute Mc[j] and Dc[j] — both depend only on previous
 *                  row, so no horizontal dependency — 8-wide int32 AVX2.
 *   Pass 2 (scalar): compute Ic[j] — has Ic[j-1] / Mc[j-1] dependency.
 *                    This is still fast because only 2 max/add ops per cell. */
static int32_t hmm_viterbi_one_avx2(
    const int8_t*   match_emit,
    const int8_t*   insert_emit,
    const int32_t*  transitions,
    int32_t         prof_len,
    const uint8_t*  target_seq,
    int32_t         target_len,
    int32_t         band_width,
    int32_t         xdrop,
    int32_t*        Mp, int32_t* Mc,
    int32_t*        Ip, int32_t* Ic,
    int32_t*        Dp, int32_t* Dc
) {
    const int32_t t_mm = transitions[0];
    const int32_t t_mi = transitions[1];
    const int32_t t_md = transitions[2];
    const int32_t t_im = transitions[3];
    const int32_t t_ii = transitions[4];
    const int32_t t_dm = transitions[5];
    const int32_t t_dd = transitions[6];

    int32_t L = prof_len, T = target_len;
    int32_t cols = T + 1;
    if (L == 0 || T == 0) return 0;

    int32_t bw = band_width;
    int32_t max_dim = L > T ? L : T;
    if (bw <= 0 || max_dim <= 50) bw = max_dim;

    for (int32_t j = 0; j < cols; j++) {
        Mp[j] = NEG_INF; Mc[j] = NEG_INF;
        Ip[j] = NEG_INF; Ic[j] = NEG_INF;
        Dp[j] = NEG_INF; Dc[j] = NEG_INF;
    }

    /* Pre-widen insert_emit to int32 for cheap gather in the scalar I pass. */
    int32_t insert_emit32[32];
    for (int32_t a = 0; a < 20; a++) insert_emit32[a] = insert_emit[a];
    for (int32_t a = 20; a < 32; a++) insert_emit32[a] = -1;  /* unknown AA */

    /* Pre-widen target letters and gather insert emissions for the whole row.
     * Also pre-allocate a scratch buffer for per-row match emissions.
     * Target is uint8; emit_row lookup per profile row happens inside i-loop. */
    static __thread int32_t target_i32_[8192];
    static __thread int32_t i_emit_row_[8192];
    static __thread int32_t m_emit_row_[8192];
    int32_t* target_i32 = target_i32_;
    int32_t* i_emit_row = i_emit_row_;
    int32_t* m_emit_scratch = m_emit_row_;
    int32_t* target_i32_heap = NULL;
    int32_t* i_emit_row_heap = NULL;
    int32_t* m_emit_heap = NULL;
    if (cols > 8192) {
        target_i32_heap = (int32_t*)malloc(cols * sizeof(int32_t));
        i_emit_row_heap = (int32_t*)malloc(cols * sizeof(int32_t));
        m_emit_heap    = (int32_t*)malloc(cols * sizeof(int32_t));
        target_i32 = target_i32_heap;
        i_emit_row = i_emit_row_heap;
        m_emit_scratch = m_emit_heap;
    }
    for (int32_t j = 0; j < T; j++) {
        uint8_t a = target_seq[j];
        int32_t ai = (a < 20) ? (int32_t)a : 20;
        target_i32[j] = ai;
        i_emit_row[j] = insert_emit32[ai];
    }

    int32_t max_score = 0;
    int32_t last_max_update = 0;

    const __m256i v_tmm = _mm256_set1_epi32(t_mm);
    const __m256i v_tim = _mm256_set1_epi32(t_im);
    const __m256i v_tdm = _mm256_set1_epi32(t_dm);
    const __m256i v_tmd = _mm256_set1_epi32(t_md);
    const __m256i v_tdd = _mm256_set1_epi32(t_dd);
    const __m256i v_zero = _mm256_setzero_si256();

    for (int32_t i = 1; i <= L; i++) {
        if (xdrop > 0 && max_score > 0 && i > 20 &&
            (i - last_max_update) > 30) {
            break;
        }

        int32_t j_center = (int32_t)(((int64_t)i * T) / L);
        int32_t j_lo = j_center - bw;
        int32_t j_hi = T - j_center < bw ? T : j_center + bw;
        if (j_lo < 1) j_lo = 1;

        for (int32_t j = j_lo - 1; j <= j_hi + 1 && j < cols; j++) {
            if (j >= 0) {
                Mc[j] = NEG_INF;
                Ic[j] = NEG_INF;
                Dc[j] = NEG_INF;
            }
        }

        const int8_t* emit_row_i8 = match_emit + (i - 1) * 20;
        /* Pre-compute per-j match emission into a scratch array so the SIMD
         * inner loop can do straight loads (gather is slow on most x86). */
        for (int32_t j = j_lo - 1; j < j_hi; j++) {
            int32_t ai = target_i32[j];
            m_emit_scratch[j] = (ai < 20) ? (int32_t)emit_row_i8[ai] : 0;
        }

        /* Pass 1: SIMD M and D for j in [j_lo, j_hi] */
        int32_t j = j_lo;
        /* Process 8 lanes at a time. A lane computes cell j..j+7. */
        for (; j + 8 <= j_hi + 1; j += 8) {
            /* Load previous row slices. Unaligned because j may be anywhere. */
            __m256i mp_jm1 = _mm256_loadu_si256((const __m256i*)(Mp + j - 1));
            __m256i ip_jm1 = _mm256_loadu_si256((const __m256i*)(Ip + j - 1));
            __m256i dp_jm1 = _mm256_loadu_si256((const __m256i*)(Dp + j - 1));
            __m256i mp_j   = _mm256_loadu_si256((const __m256i*)(Mp + j));
            __m256i dp_j   = _mm256_loadu_si256((const __m256i*)(Dp + j));

            /* best_m = max(Mp[j-1]+tmm, Ip[j-1]+tim, Dp[j-1]+tdm, 0) */
            __m256i v1 = _mm256_add_epi32(mp_jm1, v_tmm);
            __m256i v2 = _mm256_add_epi32(ip_jm1, v_tim);
            __m256i v3 = _mm256_add_epi32(dp_jm1, v_tdm);
            __m256i best_m = _mm256_max_epi32(_mm256_max_epi32(v1, v2),
                                              _mm256_max_epi32(v3, v_zero));

            /* Load precomputed emission row (straight load, no gather) */
            __m256i m_emit = _mm256_loadu_si256((const __m256i*)(m_emit_scratch + j - 1));
            __m256i mc = _mm256_add_epi32(best_m, m_emit);
            _mm256_storeu_si256((__m256i*)(Mc + j), mc);

            /* Dc[j] = max(Mp[j]+tmd, Dp[j]+tdd) */
            __m256i d1 = _mm256_add_epi32(mp_j, v_tmd);
            __m256i d2 = _mm256_add_epi32(dp_j, v_tdd);
            __m256i dc = _mm256_max_epi32(d1, d2);
            _mm256_storeu_si256((__m256i*)(Dc + j), dc);
        }
        /* Tail: scalar for remaining 0..7 cells */
        for (; j <= j_hi; j++) {
            int32_t best_m = 0;
            int32_t v;
            v = Mp[j-1] + t_mm; if (v > best_m) best_m = v;
            v = Ip[j-1] + t_im; if (v > best_m) best_m = v;
            v = Dp[j-1] + t_dm; if (v > best_m) best_m = v;
            Mc[j] = best_m + m_emit_scratch[j - 1];
            Dc[j] = max2(Mp[j] + t_md, Dp[j] + t_dd);
        }

        /* Pass 2: scalar I with j-1 dependency */
        for (j = j_lo; j <= j_hi; j++) {
            int32_t ai = target_i32[j-1];
            int32_t i_emit = i_emit_row[j-1];

            int32_t best_i = NEG_INF;
            int32_t v;
            v = Mc[j-1] + t_mi; if (v > best_i) best_i = v;
            v = Ic[j-1] + t_ii; if (v > best_i) best_i = v;
            Ic[j] = (best_i > NEG_INF / 2) ? best_i + i_emit : NEG_INF;

            if (Mc[j] > max_score) { max_score = Mc[j]; last_max_update = i; }
        }

        int32_t* tmp;
        tmp = Mp; Mp = Mc; Mc = tmp;
        tmp = Ip; Ip = Ic; Ic = tmp;
        tmp = Dp; Dp = Dc; Dc = tmp;
    }

    if (target_i32_heap) free(target_i32_heap);
    if (i_emit_row_heap) free(i_emit_row_heap);
    if (m_emit_heap)     free(m_emit_heap);

    return max_score;
}

#endif  /* HMM_HAVE_AVX2 */


/* ─── AVX2 Int16 single-pair kernel (biased, saturating) ──────────
 *
 * Idea: represent scores as int16 with a bias so they're non-negative.
 * Saturating adds (_mm256_adds_epi16) clamp overflow. If the unbiased
 * max score hits the saturation ceiling, return INT32_MIN as a sentinel
 * so the caller can re-score the pair with int32.
 *
 * 16 int16 lanes per AVX2 register → 2× more cells per instruction than
 * the int32 variant. Useful when scores comfortably fit in int16 range,
 * which is typical for protein HMM Viterbi (max_score < 30000 in the
 * overwhelming majority of pairs). */

#if HMM_HAVE_AVX2

#define I16_BIAS  ((int16_t)0)          /* no bias; unsigned sat not int16 sat */
#define I16_NEG_INF ((int16_t)(-30000)) /* enough headroom below 0 */
#define I16_SAT_MAX ((int16_t)30000)    /* if max_score >= this, overflow */

static int32_t hmm_viterbi_one_avx2_i16(
    const int8_t*   match_emit,
    const int8_t*   insert_emit,
    const int32_t*  transitions,
    int32_t         prof_len,
    const uint8_t*  target_seq,
    int32_t         target_len,
    int32_t         band_width,
    int32_t         xdrop,
    int16_t*        Mp, int16_t* Mc,
    int16_t*        Ip, int16_t* Ic,
    int16_t*        Dp, int16_t* Dc
) {
    const int16_t t_mm = (int16_t)transitions[0];
    const int16_t t_mi = (int16_t)transitions[1];
    const int16_t t_md = (int16_t)transitions[2];
    const int16_t t_im = (int16_t)transitions[3];
    const int16_t t_ii = (int16_t)transitions[4];
    const int16_t t_dm = (int16_t)transitions[5];
    const int16_t t_dd = (int16_t)transitions[6];

    int32_t L = prof_len, T = target_len;
    int32_t cols = T + 1;
    if (L == 0 || T == 0) return 0;

    int32_t bw = band_width;
    int32_t max_dim = L > T ? L : T;
    if (bw <= 0 || max_dim <= 50) bw = max_dim;

    for (int32_t j = 0; j < cols; j++) {
        Mp[j] = I16_NEG_INF; Mc[j] = I16_NEG_INF;
        Ip[j] = I16_NEG_INF; Ic[j] = I16_NEG_INF;
        Dp[j] = I16_NEG_INF; Dc[j] = I16_NEG_INF;
    }

    /* Per-row scratch: match + insert emission per j */
    static __thread int16_t m_emit_scr_[8192];
    static __thread int16_t i_emit_scr_[8192];
    int16_t* m_emit_scr = m_emit_scr_;
    int16_t* i_emit_scr = i_emit_scr_;
    int16_t* m_emit_heap = NULL;
    int16_t* i_emit_heap = NULL;
    if (cols > 8192) {
        m_emit_heap = (int16_t*)malloc(cols * sizeof(int16_t));
        i_emit_heap = (int16_t*)malloc(cols * sizeof(int16_t));
        m_emit_scr = m_emit_heap;
        i_emit_scr = i_emit_heap;
    }
    /* Pre-fill insert emissions (profile-independent) */
    for (int32_t j = 0; j < T; j++) {
        uint8_t a = target_seq[j];
        i_emit_scr[j] = (a < 20) ? (int16_t)insert_emit[a] : (int16_t)-1;
    }

    int16_t max_score = 0;
    int32_t last_max_update = 0;
    int32_t overflow = 0;

    const __m256i v_tmm = _mm256_set1_epi16(t_mm);
    const __m256i v_tim = _mm256_set1_epi16(t_im);
    const __m256i v_tdm = _mm256_set1_epi16(t_dm);
    const __m256i v_tmd = _mm256_set1_epi16(t_md);
    const __m256i v_tdd = _mm256_set1_epi16(t_dd);
    const __m256i v_zero = _mm256_setzero_si256();
    const __m256i v_sat = _mm256_set1_epi16(I16_SAT_MAX);

    for (int32_t i = 1; i <= L; i++) {
        if (xdrop > 0 && max_score > 0 && i > 20 &&
            (i - last_max_update) > 30) break;

        int32_t j_center = (int32_t)(((int64_t)i * T) / L);
        int32_t j_lo = j_center - bw;
        int32_t j_hi = T - j_center < bw ? T : j_center + bw;
        if (j_lo < 1) j_lo = 1;

        for (int32_t j = j_lo - 1; j <= j_hi + 1 && j < cols; j++) {
            if (j >= 0) { Mc[j] = I16_NEG_INF; Ic[j] = I16_NEG_INF; Dc[j] = I16_NEG_INF; }
        }

        const int8_t* emit_row_i8 = match_emit + (i - 1) * 20;
        for (int32_t j = j_lo - 1; j < j_hi; j++) {
            uint8_t a = target_seq[j];
            m_emit_scr[j] = (a < 20) ? (int16_t)emit_row_i8[a] : (int16_t)0;
        }

        /* Pass 1: SIMD M, D (16 lanes/reg) */
        __m256i v_row_max = v_zero;
        int32_t j = j_lo;
        for (; j + 16 <= j_hi + 1; j += 16) {
            __m256i mp_jm1 = _mm256_loadu_si256((const __m256i*)(Mp + j - 1));
            __m256i ip_jm1 = _mm256_loadu_si256((const __m256i*)(Ip + j - 1));
            __m256i dp_jm1 = _mm256_loadu_si256((const __m256i*)(Dp + j - 1));
            __m256i mp_j   = _mm256_loadu_si256((const __m256i*)(Mp + j));
            __m256i dp_j   = _mm256_loadu_si256((const __m256i*)(Dp + j));

            __m256i v1 = _mm256_adds_epi16(mp_jm1, v_tmm);
            __m256i v2 = _mm256_adds_epi16(ip_jm1, v_tim);
            __m256i v3 = _mm256_adds_epi16(dp_jm1, v_tdm);
            __m256i best_m = _mm256_max_epi16(_mm256_max_epi16(v1, v2),
                                              _mm256_max_epi16(v3, v_zero));
            __m256i m_emit = _mm256_loadu_si256((const __m256i*)(m_emit_scr + j - 1));
            __m256i mc = _mm256_adds_epi16(best_m, m_emit);
            _mm256_storeu_si256((__m256i*)(Mc + j), mc);
            v_row_max = _mm256_max_epi16(v_row_max, mc);

            __m256i d1 = _mm256_adds_epi16(mp_j, v_tmd);
            __m256i d2 = _mm256_adds_epi16(dp_j, v_tdd);
            __m256i dc = _mm256_max_epi16(d1, d2);
            _mm256_storeu_si256((__m256i*)(Dc + j), dc);
        }
        /* scalar tail */
        for (; j <= j_hi; j++) {
            int32_t best_m = 0, v;
            v = (int32_t)Mp[j-1] + t_mm; if (v > best_m) best_m = v;
            v = (int32_t)Ip[j-1] + t_im; if (v > best_m) best_m = v;
            v = (int32_t)Dp[j-1] + t_dm; if (v > best_m) best_m = v;
            int32_t mc_v = best_m + m_emit_scr[j-1];
            if (mc_v > 32767) mc_v = 32767;
            if (mc_v < -32768) mc_v = -32768;
            Mc[j] = (int16_t)mc_v;
            int32_t dc_v_1 = (int32_t)Mp[j] + t_md;
            int32_t dc_v_2 = (int32_t)Dp[j] + t_dd;
            int32_t dc_v = dc_v_1 > dc_v_2 ? dc_v_1 : dc_v_2;
            if (dc_v > 32767) dc_v = 32767;
            if (dc_v < -32768) dc_v = -32768;
            Dc[j] = (int16_t)dc_v;
        }

        /* Pass 2: scalar I with j-1 dep, also max tracking */
        for (j = j_lo; j <= j_hi; j++) {
            int32_t best_i = I16_NEG_INF, v;
            v = (int32_t)Mc[j-1] + t_mi; if (v > best_i) best_i = v;
            v = (int32_t)Ic[j-1] + t_ii; if (v > best_i) best_i = v;
            int32_t ic_v;
            if (best_i > I16_NEG_INF / 2) {
                ic_v = best_i + i_emit_scr[j-1];
                if (ic_v > 32767) ic_v = 32767;
                if (ic_v < -32768) ic_v = -32768;
            } else {
                ic_v = I16_NEG_INF;
            }
            Ic[j] = (int16_t)ic_v;

            if (Mc[j] > max_score) { max_score = Mc[j]; last_max_update = i; }
            if (Mc[j] >= I16_SAT_MAX) overflow = 1;
        }

        int16_t* tmp;
        tmp = Mp; Mp = Mc; Mc = tmp;
        tmp = Ip; Ip = Ic; Ic = tmp;
        tmp = Dp; Dp = Dc; Dc = tmp;
    }

    if (m_emit_heap) free(m_emit_heap);
    if (i_emit_heap) free(i_emit_heap);

    if (overflow) return INT32_MIN;  /* caller must re-score in int32 */
    return (int32_t)max_score;
}

#endif  /* HMM_HAVE_AVX2 */


/* ─── Batch interface ───────────────────────────────────────────── */

void batch_hmm_viterbi_c(
    const int8_t*   flat_match_emit,  /* (sum_L, 20) row-major */
    const int8_t*   insert_emit,      /* (20,) */
    const int32_t*  transitions,      /* (7,) */
    const int64_t*  prof_offsets,     /* per-query */
    const int32_t*  prof_lengths,    /* per-query */
    const uint8_t*  target_flat,
    const int64_t*  target_offsets,
    const int32_t*  target_lengths,
    const int32_t*  pairs,           /* [M*2]: (query_idx, target_idx) */
    int32_t         M,
    int32_t         band_width,
    int32_t*        out_scores       /* [M] */
) {
    /* X-drop disabled in default batch entry point; use _xdrop variant to enable. */
    int32_t xdrop = 0;
    /* Find max sequence length for workspace allocation */
    int32_t max_len = 0;
    for (int32_t p = 0; p < M; p++) {
        int32_t qi = pairs[p * 2];
        int32_t ti = pairs[p * 2 + 1];
        int32_t plen = prof_lengths[qi];
        int32_t tlen = target_lengths[ti];
        if (plen > max_len) max_len = plen;
        if (tlen > max_len) max_len = tlen;
    }

    int32_t ws_size = max_len + 2;

    /* With dynamic teams a later region can be larger than the probe.
     * Bound each scoring team by its allocated workspace count. */
    int32_t n_threads_actual;
    #pragma omp parallel
    {
        #pragma omp single
        n_threads_actual = omp_get_num_threads();
    }

    /* Allocate all workspace in one contiguous block per thread */
    int32_t** all_ws = (int32_t**)calloc(n_threads_actual * 6, sizeof(int32_t*));
    for (int32_t t = 0; t < n_threads_actual; t++) {
        for (int32_t s = 0; s < 6; s++) {
            all_ws[t * 6 + s] = (int32_t*)calloc(ws_size, sizeof(int32_t));
        }
    }

    #pragma omp parallel num_threads(n_threads_actual)
    {
        int32_t tid = omp_get_thread_num();
        int32_t* Mp = all_ws[tid * 6 + 0];
        int32_t* Mc = all_ws[tid * 6 + 1];
        int32_t* Ip = all_ws[tid * 6 + 2];
        int32_t* Ic = all_ws[tid * 6 + 3];
        int32_t* Dp = all_ws[tid * 6 + 4];
        int32_t* Dc = all_ws[tid * 6 + 5];

        #pragma omp for schedule(dynamic, 64)
        for (int32_t p = 0; p < M; p++) {
            int32_t qi = pairs[p * 2];
            int32_t ti = pairs[p * 2 + 1];

            int64_t p_off = prof_offsets[qi];
            int32_t p_len = prof_lengths[qi];
            int64_t t_off = target_offsets[ti];
            int32_t t_len = target_lengths[ti];

            out_scores[p] = hmm_viterbi_one(
                flat_match_emit + p_off * 20,
                insert_emit,
                transitions,
                p_len,
                target_flat + t_off,
                t_len,
                band_width,
                xdrop,
                Mp, Mc, Ip, Ic, Dp, Dc
            );
        }
    }

    for (int32_t t = 0; t < n_threads_actual; t++) {
        for (int32_t s = 0; s < 6; s++) {
            free(all_ws[t * 6 + s]);
        }
    }
    free(all_ws);
}


/* ─── Batch interface with X-drop ────────────────────────────────── */
void batch_hmm_viterbi_xdrop_c(
    const int8_t*   flat_match_emit,
    const int8_t*   insert_emit,
    const int32_t*  transitions,
    const int64_t*  prof_offsets,
    const int32_t*  prof_lengths,
    const uint8_t*  target_flat,
    const int64_t*  target_offsets,
    const int32_t*  target_lengths,
    const int32_t*  pairs,
    int32_t         M,
    int32_t         band_width,
    int32_t         xdrop,           /* rows-without-improvement cutoff; 0 disables */
    int32_t*        out_scores
) {
    int32_t max_len = 0;
    for (int32_t p = 0; p < M; p++) {
        int32_t qi = pairs[p * 2];
        int32_t ti = pairs[p * 2 + 1];
        int32_t plen = prof_lengths[qi];
        int32_t tlen = target_lengths[ti];
        if (plen > max_len) max_len = plen;
        if (tlen > max_len) max_len = tlen;
    }
    int32_t ws_size = max_len + 2;

    int32_t n_threads_actual = 1;
    #pragma omp parallel
    {
        #pragma omp single
        n_threads_actual = omp_get_num_threads();
    }

    int32_t** all_ws = (int32_t**)calloc(n_threads_actual * 6, sizeof(int32_t*));
    for (int32_t t = 0; t < n_threads_actual; t++)
        for (int32_t s = 0; s < 6; s++)
            all_ws[t * 6 + s] = (int32_t*)calloc(ws_size, sizeof(int32_t));

    #pragma omp parallel num_threads(n_threads_actual)
    {
        int32_t tid = omp_get_thread_num();
        int32_t* Mp = all_ws[tid * 6 + 0];
        int32_t* Mc = all_ws[tid * 6 + 1];
        int32_t* Ip = all_ws[tid * 6 + 2];
        int32_t* Ic = all_ws[tid * 6 + 3];
        int32_t* Dp = all_ws[tid * 6 + 4];
        int32_t* Dc = all_ws[tid * 6 + 5];

        #pragma omp for schedule(dynamic, 64)
        for (int32_t p = 0; p < M; p++) {
            int32_t qi = pairs[p * 2];
            int32_t ti = pairs[p * 2 + 1];
            int64_t p_off = prof_offsets[qi];
            int32_t p_len = prof_lengths[qi];
            int64_t t_off = target_offsets[ti];
            int32_t t_len = target_lengths[ti];
            out_scores[p] = hmm_viterbi_one(
                flat_match_emit + p_off * 20,
                insert_emit, transitions, p_len,
                target_flat + t_off, t_len, band_width, xdrop,
                Mp, Mc, Ip, Ic, Dp, Dc);
        }
    }

    for (int32_t t = 0; t < n_threads_actual; t++)
        for (int32_t s = 0; s < 6; s++)
            free(all_ws[t * 6 + s]);
    free(all_ws);
}


/* ─── AVX2 Batch ─────────────────────────────────────────────────── */
void batch_hmm_viterbi_avx2_c(
    const int8_t*   flat_match_emit,
    const int8_t*   insert_emit,
    const int32_t*  transitions,
    const int64_t*  prof_offsets,
    const int32_t*  prof_lengths,
    const uint8_t*  target_flat,
    const int64_t*  target_offsets,
    const int32_t*  target_lengths,
    const int32_t*  pairs,
    int32_t         M,
    int32_t         band_width,
    int32_t         xdrop,
    int32_t*        out_scores
) {
#if HMM_HAVE_AVX2
    int32_t max_len = 0;
    for (int32_t p = 0; p < M; p++) {
        int32_t qi = pairs[p * 2];
        int32_t ti = pairs[p * 2 + 1];
        int32_t plen = prof_lengths[qi];
        int32_t tlen = target_lengths[ti];
        if (plen > max_len) max_len = plen;
        if (tlen > max_len) max_len = tlen;
    }
    /* Keep 16 tail elements, then round to aligned_alloc's 64-byte unit. */
    size_t ws_size = ((size_t)max_len + 16 + 15) & ~(size_t)15;

    int32_t n_threads_actual = 1;
    #pragma omp parallel
    {
        #pragma omp single
        n_threads_actual = omp_get_num_threads();
    }

    int32_t** all_ws = (int32_t**)calloc(n_threads_actual * 6, sizeof(int32_t*));
    for (int32_t t = 0; t < n_threads_actual; t++)
        for (int32_t s = 0; s < 6; s++)
            all_ws[t * 6 + s] = (int32_t*)aligned_alloc(64, ws_size * sizeof(int32_t));

    #pragma omp parallel num_threads(n_threads_actual)
    {
        int32_t tid = omp_get_thread_num();
        int32_t* Mp = all_ws[tid * 6 + 0];
        int32_t* Mc = all_ws[tid * 6 + 1];
        int32_t* Ip = all_ws[tid * 6 + 2];
        int32_t* Ic = all_ws[tid * 6 + 3];
        int32_t* Dp = all_ws[tid * 6 + 4];
        int32_t* Dc = all_ws[tid * 6 + 5];

        #pragma omp for schedule(dynamic, 64)
        for (int32_t p = 0; p < M; p++) {
            int32_t qi = pairs[p * 2];
            int32_t ti = pairs[p * 2 + 1];
            int64_t p_off = prof_offsets[qi];
            int32_t p_len = prof_lengths[qi];
            int64_t t_off = target_offsets[ti];
            int32_t t_len = target_lengths[ti];
            out_scores[p] = hmm_viterbi_one_avx2(
                flat_match_emit + p_off * 20,
                insert_emit, transitions, p_len,
                target_flat + t_off, t_len, band_width, xdrop,
                Mp, Mc, Ip, Ic, Dp, Dc);
        }
    }

    for (int32_t t = 0; t < n_threads_actual; t++)
        for (int32_t s = 0; s < 6; s++)
            free(all_ws[t * 6 + s]);
    free(all_ws);
#else
    /* No AVX2: fall back to scalar */
    batch_hmm_viterbi_xdrop_c(flat_match_emit, insert_emit, transitions,
        prof_offsets, prof_lengths, target_flat, target_offsets, target_lengths,
        pairs, M, band_width, xdrop, out_scores);
#endif
}


/* ─── Int16 Batch (AVX2, saturating, int32 fallback on overflow) ─── */
void batch_hmm_viterbi_int16_c(
    const int8_t*   flat_match_emit,
    const int8_t*   insert_emit,
    const int32_t*  transitions,
    const int64_t*  prof_offsets,
    const int32_t*  prof_lengths,
    const uint8_t*  target_flat,
    const int64_t*  target_offsets,
    const int32_t*  target_lengths,
    const int32_t*  pairs,
    int32_t         M,
    int32_t         band_width,
    int32_t         xdrop,
    int32_t*        out_scores,
    int32_t*        out_n_overflow
) {
#if HMM_HAVE_AVX2
    int32_t max_len = 0;
    for (int32_t p = 0; p < M; p++) {
        int32_t qi = pairs[p * 2];
        int32_t ti = pairs[p * 2 + 1];
        int32_t plen = prof_lengths[qi];
        int32_t tlen = target_lengths[ti];
        if (plen > max_len) max_len = plen;
        if (tlen > max_len) max_len = tlen;
    }
    /* A multiple of 32 elements aligns both the int16 and int32 sizes. */
    size_t ws_size = ((size_t)max_len + 32 + 31) & ~(size_t)31;

    int32_t n_threads_actual = 1;
    #pragma omp parallel
    {
        #pragma omp single
        n_threads_actual = omp_get_num_threads();
    }

    /* Per-thread: 6 int16 arrays for main + 6 int32 arrays for fallback */
    int16_t** ws16 = (int16_t**)calloc(n_threads_actual * 6, sizeof(int16_t*));
    int32_t** ws32 = (int32_t**)calloc(n_threads_actual * 6, sizeof(int32_t*));
    for (int32_t t = 0; t < n_threads_actual; t++) {
        for (int32_t s = 0; s < 6; s++) {
            ws16[t * 6 + s] = (int16_t*)aligned_alloc(64, ws_size * sizeof(int16_t));
            ws32[t * 6 + s] = (int32_t*)aligned_alloc(64, ws_size * sizeof(int32_t));
        }
    }

    int32_t n_overflow = 0;

    #pragma omp parallel num_threads(n_threads_actual) reduction(+:n_overflow)
    {
        int32_t tid = omp_get_thread_num();
        int16_t* Mp = ws16[tid * 6 + 0];
        int16_t* Mc = ws16[tid * 6 + 1];
        int16_t* Ip = ws16[tid * 6 + 2];
        int16_t* Ic = ws16[tid * 6 + 3];
        int16_t* Dp = ws16[tid * 6 + 4];
        int16_t* Dc = ws16[tid * 6 + 5];
        int32_t* Mp32 = ws32[tid * 6 + 0];
        int32_t* Mc32 = ws32[tid * 6 + 1];
        int32_t* Ip32 = ws32[tid * 6 + 2];
        int32_t* Ic32 = ws32[tid * 6 + 3];
        int32_t* Dp32 = ws32[tid * 6 + 4];
        int32_t* Dc32 = ws32[tid * 6 + 5];

        #pragma omp for schedule(dynamic, 64)
        for (int32_t p = 0; p < M; p++) {
            int32_t qi = pairs[p * 2];
            int32_t ti = pairs[p * 2 + 1];
            int64_t p_off = prof_offsets[qi];
            int32_t p_len = prof_lengths[qi];
            int64_t t_off = target_offsets[ti];
            int32_t t_len = target_lengths[ti];

            int32_t s = hmm_viterbi_one_avx2_i16(
                flat_match_emit + p_off * 20,
                insert_emit, transitions, p_len,
                target_flat + t_off, t_len, band_width, xdrop,
                Mp, Mc, Ip, Ic, Dp, Dc);

            if (s == INT32_MIN) {
                /* Overflow: re-score with int32 */
                s = hmm_viterbi_one(
                    flat_match_emit + p_off * 20,
                    insert_emit, transitions, p_len,
                    target_flat + t_off, t_len, band_width, xdrop,
                    Mp32, Mc32, Ip32, Ic32, Dp32, Dc32);
                n_overflow++;
            }
            out_scores[p] = s;
        }
    }

    if (out_n_overflow) *out_n_overflow = n_overflow;

    for (int32_t t = 0; t < n_threads_actual; t++)
        for (int32_t s = 0; s < 6; s++) { free(ws16[t * 6 + s]); free(ws32[t * 6 + s]); }
    free(ws16); free(ws32);
#else
    batch_hmm_viterbi_xdrop_c(flat_match_emit, insert_emit, transitions,
        prof_offsets, prof_lengths, target_flat, target_offsets, target_lengths,
        pairs, M, band_width, xdrop, out_scores);
    if (out_n_overflow) *out_n_overflow = 0;
#endif
}


/* ─── Inter-pair SIMD: 8 pairs per AVX2 register ─────────────────── *
 *
 * Processes 8 pairs that share the SAME profile in parallel. Each AVX2
 * int32 lane runs an independent DP for one pair — no within-pair
 * dependency gymnastics, just 8 pairs in lockstep.
 *
 * Caller pre-groups pairs by profile id and passes 8 target indices per
 * group. If fewer than 8 targets are in the final group, caller pads
 * with a dummy target (length-0; the kernel detects and emits score=0).
 *
 * Memory: per batch needs 6 vector arrays of size max_T+2 for the DP
 * workspace, plus a packed-targets array (8, max_T) int32. All thread-local.
 */

#if HMM_HAVE_AVX2

static void hmm_viterbi_batch8_avx2(
    const int8_t*   match_emit,        /* (L, 20) for the shared profile */
    const int8_t*   insert_emit,       /* (20,) */
    const int32_t*  transitions,       /* (7,) */
    int32_t         L,                  /* profile length */
    const uint8_t* const targets[8],   /* 8 target sequences */
    const int32_t   target_lens[8],    /* their lengths */
    int32_t         band_width,
    __m256i*        Mp, __m256i* Mc,   /* (max_T+2) each — workspace */
    __m256i*        Ip, __m256i* Ic,
    __m256i*        Dp, __m256i* Dc,
    int32_t*        targets_packed,     /* (max_T, 8) int32 — per-column letters */
    int32_t         out_scores[8],
    int32_t         center_recurrence
) {
    const int32_t t_mm = transitions[0];
    const int32_t t_mi = transitions[1];
    const int32_t t_md = transitions[2];
    const int32_t t_im = transitions[3];
    const int32_t t_ii = transitions[4];
    const int32_t t_dm = transitions[5];
    const int32_t t_dd = transitions[6];

    /* Find max target length */
    int32_t max_T = 0;
    for (int l = 0; l < 8; l++) if (target_lens[l] > max_T) max_T = target_lens[l];
    if (L == 0 || max_T == 0) {
        for (int l = 0; l < 8; l++) out_scores[l] = 0;
        return;
    }

#if HMM_VBMI_LOOKUP
    /* Pack 8 target sequences column-wise so targets_packed[j*8 + lane]
     * = target[lane][j]. Lanes whose target is shorter than max_T get
     * filler 20 (clamped to emit_row[20] = 0 below). */
    for (int32_t j = 0; j < max_T; j++) {
        for (int l = 0; l < 8; l++) {
            if (j < target_lens[l]) {
                uint8_t a = targets[l][j];
                targets_packed[j * 8 + l] = (a < 20) ? (int32_t)a : 20;
            } else {
                targets_packed[j * 8 + l] = 20;  /* past end → emit 0 */
            }
        }
    }

#else
    /* Two shuffle controls and one signed insert score per target.
     * The unused half of each lookup returns zero via the high bit. */
    uint8_t* packed = (uint8_t*)targets_packed;
    for (int32_t j = 0; j < max_T; j++) {
        uint8_t* column = packed + 24 * (size_t)j;
        for (int l = 0; l < 8; l++) {
            uint8_t a = j < target_lens[l] ? targets[l][j] : 20;
            column[l] = a < 16 ? a : 0x80;
            column[8 + l] = a >= 16 && a < 20 ? a - 16 : 0x80;
            column[16 + l] = a < 20 ? insert_emit[a] : -1;
        }
    }
#endif

    /* Per-lane target-length vector, used to mask max_score updates */
    int32_t tlens_a[8] __attribute__((aligned(32)));
    for (int l = 0; l < 8; l++) tlens_a[l] = target_lens[l];
    __m256i v_tlens = _mm256_load_si256((__m256i*)tlens_a);

    /* Initialize workspace rows to NEG_INF */
    const __m256i v_neg_inf = _mm256_set1_epi32(NEG_INF);
    for (int32_t j = 0; j <= max_T + 1; j++) {
        Mp[j] = v_neg_inf; Mc[j] = v_neg_inf;
        Ip[j] = v_neg_inf; Ic[j] = v_neg_inf;
        Dp[j] = v_neg_inf; Dc[j] = v_neg_inf;
    }

    __m256i v_max_score = _mm256_setzero_si256();
    const __m256i v_tmm = _mm256_set1_epi32(t_mm);
    const __m256i v_tim = _mm256_set1_epi32(t_im);
    const __m256i v_tdm = _mm256_set1_epi32(t_dm);
    const __m256i v_tmi = _mm256_set1_epi32(t_mi);
    const __m256i v_tii = _mm256_set1_epi32(t_ii);
    const __m256i v_tmd = _mm256_set1_epi32(t_md);
    const __m256i v_tdd = _mm256_set1_epi32(t_dd);
    const __m256i v_zero = _mm256_setzero_si256();

    /* Index 20 holds (0, -1) for unknown or past-end letters. Only 20
     * bytes belong to each table, including the final row of a profile. */
#if HMM_VBMI_LOOKUP
    const __mmask32 amino_acids = (1u << 20) - 1;
    const __m256i insert_table = _mm256_mask_loadu_epi8(
        _mm256_set1_epi8(-1), amino_acids, insert_emit);
#endif

    /* Per-lane banding. Each lane's band is centered on its own
     * proportional diagonal j_center = i*T_lane/L, half-width bw.
     * The j-loop runs over the UNION of all lane bands; a per-j SIMD
     * mask (in_band) marks which lanes are active at that j.
     */
    /* Match scalar semantics even when short and long targets share a batch. */
    int32_t lane_bw[8];
    for (int l = 0; l < 8; l++) {
        int32_t max_dim = L > target_lens[l] ? L : target_lens[l];
        lane_bw[l] = (band_width <= 0 || max_dim <= 50) ? max_dim : band_width;
    }
    const __m256i v_one_i = _mm256_set1_epi32(1);
    int32_t lane_center[8] = {0};
    int32_t lane_quotient[8], lane_remainder[8];
    int64_t lane_residual[8] = {0};
    if (center_recurrence) {
        for (int l = 0; l < 8; l++) {
            lane_quotient[l] = target_lens[l] / L;
            lane_remainder[l] = target_lens[l] % L;
        }
    }

    for (int32_t i = 1; i <= L; i++) {
        const int8_t* emit_row_i8 = match_emit + (i - 1) * 20;
#if HMM_VBMI_LOOKUP
        const __m256i match_table = _mm256_maskz_loadu_epi8(amino_acids, emit_row_i8);
#else
        const __m128i low = _mm_loadu_si128((const __m128i*)emit_row_i8);
        int32_t last_four;
        memcpy(&last_four, emit_row_i8 + 16, sizeof(last_four));
        const __m128i high = _mm_cvtsi32_si128(last_four);
#endif

        /* Per-lane j_center = (i * T) / L, j_lo/j_hi = center ± bw,
         * clamped to [1, T]. SIMD doesn't have integer division, so the
         * center step is scalar for the 8 lanes. */
        int32_t jlo_arr[8] __attribute__((aligned(32)));
        int32_t jhi_arr[8] __attribute__((aligned(32)));
        int32_t j_lo_min = max_T + 1, j_hi_max = 0;
        for (int l = 0; l < 8; l++) {
            int32_t tl = target_lens[l];
            if (tl == 0) { jlo_arr[l] = max_T + 1; jhi_arr[l] = 0; continue; }
            int32_t jc;
            if (center_recurrence) {
                /* Exactly floor(i*T/L), with a wide residual for int32 lengths. */
                lane_center[l] += lane_quotient[l];
                lane_residual[l] += lane_remainder[l];
                if (lane_residual[l] >= L) {
                    lane_center[l]++;
                    lane_residual[l] -= L;
                }
                jc = lane_center[l];
            } else {
                jc = (int32_t)(((int64_t)i * tl) / L);
            }
            int32_t bw = lane_bw[l];
            int32_t jl = jc - bw; if (jl < 1) jl = 1;
            int32_t jh = tl - jc < bw ? tl : jc + bw;
            jlo_arr[l] = jl; jhi_arr[l] = jh;
            if (jl < j_lo_min) j_lo_min = jl;
            if (jh > j_hi_max) j_hi_max = jh;
        }
        if (j_lo_min > j_hi_max) continue;  /* no lane is active this row */

        __m256i v_jlo = _mm256_load_si256((const __m256i*)jlo_arr);
        __m256i v_jhi = _mm256_load_si256((const __m256i*)jhi_arr);

        /* Interior cells are overwritten before same-row reads; only the
         * exterior boundaries require initialization in the opt-in build. */
#if defined(HMM_VITERBI_BOUNDARY_CLEAR_ONLY) && HMM_VITERBI_BOUNDARY_CLEAR_ONLY
        const int32_t j_left = j_lo_min - 1;
        const int32_t j_right = j_hi_max + 1;
        Mc[j_left] = v_neg_inf; Ic[j_left] = v_neg_inf; Dc[j_left] = v_neg_inf;
        Mc[j_right] = v_neg_inf; Ic[j_right] = v_neg_inf; Dc[j_right] = v_neg_inf;
#else
        for (int32_t j = j_lo_min - 1; j <= j_hi_max + 1 && j <= max_T + 1; j++) {
            if (j >= 0) { Mc[j] = v_neg_inf; Ic[j] = v_neg_inf; Dc[j] = v_neg_inf; }
        }
#endif

        for (int32_t j = j_lo_min; j <= j_hi_max; j++) {
            __m256i v_j = _mm256_set1_epi32(j);
            /* in_band[l] = (j >= jlo[l]) && (j <= jhi[l])
             *            = (j > jlo-1) && (jhi+1 > j) */
            __m256i in_band = _mm256_and_si256(
                _mm256_cmpgt_epi32(v_j, _mm256_sub_epi32(v_jlo, v_one_i)),
                _mm256_cmpgt_epi32(_mm256_add_epi32(v_jhi, v_one_i), v_j));
#if HMM_VBMI_LOOKUP
            /* Per-lane target letters for this column — one aligned load */
            __m256i letters = _mm256_load_si256(
                (const __m256i*)&targets_packed[(j - 1) * 8]);

            /* Each lane's low byte indexes a signed emission in the register. */
            __m256i m_bytes = _mm256_permutexvar_epi8(letters, match_table);
            __m256i i_bytes = _mm256_permutexvar_epi8(letters, insert_table);
            __m256i m_emit = _mm256_srai_epi32(_mm256_slli_epi32(m_bytes, 24), 24);
            __m256i i_emit = _mm256_srai_epi32(_mm256_slli_epi32(i_bytes, 24), 24);
#else
            const uint8_t* column = packed + 24 * (size_t)(j - 1);
            __m128i a = _mm_shuffle_epi8(low, _mm_loadl_epi64((const __m128i*)column));
            __m128i b = _mm_shuffle_epi8(high, _mm_loadl_epi64((const __m128i*)(column + 8)));
            __m256i m_emit = _mm256_cvtepi8_epi32(_mm_or_si128(a, b));
            __m256i i_emit = _mm256_cvtepi8_epi32(_mm_loadl_epi64((const __m128i*)(column + 16)));
#endif

            /* M[i,j] = max(Mp[j-1]+tMM, Ip[j-1]+tIM, Dp[j-1]+tDM, 0) + m_emit */
            __m256i m1 = _mm256_add_epi32(Mp[j-1], v_tmm);
            __m256i m2 = _mm256_add_epi32(Ip[j-1], v_tim);
            __m256i m3 = _mm256_add_epi32(Dp[j-1], v_tdm);
            __m256i best_m = _mm256_max_epi32(
                _mm256_max_epi32(m1, m2),
                _mm256_max_epi32(m3, v_zero));
            __m256i mc_j = _mm256_add_epi32(best_m, m_emit);
            /* Write NEG_INF for out-of-band lanes so they don't leak
             * into the next iteration's j-1 reads. */
            mc_j = _mm256_blendv_epi8(v_neg_inf, mc_j, in_band);
            Mc[j] = mc_j;

            /* I[i,j] = max(Mc[j-1]+tMI, Ic[j-1]+tII) + i_emit */
            __m256i i1 = _mm256_add_epi32(Mc[j-1], v_tmi);
            __m256i i2 = _mm256_add_epi32(Ic[j-1], v_tii);
            __m256i best_i = _mm256_max_epi32(i1, i2);
            __m256i i_valid = _mm256_cmpgt_epi32(best_i,
                _mm256_set1_epi32(NEG_INF / 2));
            __m256i ic_j = _mm256_blendv_epi8(v_neg_inf,
                _mm256_add_epi32(best_i, i_emit), i_valid);
            ic_j = _mm256_blendv_epi8(v_neg_inf, ic_j, in_band);
            Ic[j] = ic_j;

            /* D[i,j] = max(Mp[j]+tMD, Dp[j]+tDD) */
            __m256i d1 = _mm256_add_epi32(Mp[j], v_tmd);
            __m256i d2 = _mm256_add_epi32(Dp[j], v_tdd);
            __m256i dc_j = _mm256_max_epi32(d1, d2);
            dc_j = _mm256_blendv_epi8(v_neg_inf, dc_j, in_band);
            Dc[j] = dc_j;

            /* Max score only on in-band lanes (target length was
             * already baked into jhi clamping). */
            __m256i mc_masked = _mm256_blendv_epi8(v_neg_inf, mc_j, in_band);
            v_max_score = _mm256_max_epi32(v_max_score, mc_masked);
        }  /* end j loop */

        /* Swap rows via pointer rotation */
        __m256i* tmp;
        tmp = Mp; Mp = Mc; Mc = tmp;
        tmp = Ip; Ip = Ic; Ic = tmp;
        tmp = Dp; Dp = Dc; Dc = tmp;
    }

    /* Spill the 8 max_score lanes */
    int32_t max_a[8] __attribute__((aligned(32)));
    _mm256_store_si256((__m256i*)max_a, v_max_score);
    for (int l = 0; l < 8; l++) {
        out_scores[l] = (target_lens[l] > 0) ? max_a[l] : 0;
    }
}


#if HMM_BATCH16
/* A column stores only the transitions needed by the next row. H goes
 * diagonally to M, D goes vertically to D. The horizontal I dependency
 * stays in registers. Band edges move monotonically right: columns above
 * the high edge are untouched, and only one column left of the low edge
 * can be read as a diagonal predecessor. */
static void hmm_viterbi_batch16(
    const int8_t* match_emit, const int8_t* insert_emit, const int32_t* tr,
    int32_t L, const uint8_t* const targets[16], const int32_t lens[16],
    int32_t band_width, __m512i* H, __m512i* D, __m128i* packed, int32_t* scores
) {
    int32_t longest = 0, width[16];
    for (int l = 0; l < 16; l++) {
        int32_t dim = L > lens[l] ? L : lens[l];
        width[l] = band_width <= 0 || dim <= 50 ? dim : band_width;
        if (lens[l] > longest) longest = lens[l];
    }
    if (!L || !longest) {
        memset(scores, 0, 16 * sizeof(int32_t));
        return;
    }
    const __m512i zero = _mm512_setzero_si512();
    const __m512i neg = _mm512_set1_epi32(NEG_INF);
    const __m512i mm = _mm512_set1_epi32(tr[0]), mi = _mm512_set1_epi32(tr[1]);
    const __m512i md = _mm512_set1_epi32(tr[2]), im = _mm512_set1_epi32(tr[3]);
    const __m512i ii = _mm512_set1_epi32(tr[4]), dm = _mm512_set1_epi32(tr[5]);
    const __m512i dd = _mm512_set1_epi32(tr[6]);
    const __m512i empty_d = _mm512_add_epi32(neg, _mm512_max_epi32(md, dd));
    const __m512i empty_h = _mm512_max_epi32(zero, _mm512_add_epi32(
        neg, _mm512_max_epi32(mm, _mm512_max_epi32(im, dm))));
    const __mmask64 aa = (1u << 20) - 1;
    const __m512i insert_table = _mm512_mask_loadu_epi8(_mm512_set1_epi8(-1), aa, insert_emit);
    const int uniform = !_mm512_cmpneq_epi8_mask(insert_table, _mm512_set1_epi8(-1));

    H[0] = empty_h;
    for (int32_t j = 1; j <= longest; j++) {
        uint8_t letters[16];
        for (int l = 0; l < 16; l++)
            letters[l] = j <= lens[l] && targets[l][j-1] < 20 ? targets[l][j-1] : 20;
        packed[j-1] = _mm_loadu_si128((const __m128i*)letters);
        H[j] = empty_h;
        D[j] = empty_d;
    }

    __m512i best = zero;
    for (int32_t i = 1; i <= L; i++) {
        const __m512i table = _mm512_maskz_loadu_epi8(aa, match_emit + (size_t)(i-1)*20);
        int32_t starts[16], ends[16], lo = longest, hi = 0;
        for (int l = 0; l < 16; l++) {
            int32_t center = (int32_t)(((int64_t)i * lens[l]) / L);
            starts[l] = center > width[l] ? center - width[l] : 1;
            ends[l] = lens[l] - center < width[l] ? lens[l] : center + width[l];
            if (lens[l] && starts[l] < lo) lo = starts[l];
            if (ends[l] > hi) hi = ends[l];
        }
        const __m512i left = _mm512_loadu_si512(starts);
        const __m512i right = _mm512_loadu_si512(ends);
        __m512i diagonal = H[lo-1], prev_m = neg, prev_i = neg;
        /* Consume the old diagonal first; if lo repeats, this column
         * must be out of band on the next row. */
        H[lo-1] = empty_h;
        for (int32_t j = lo; j <= hi; j++) {
            const __m512i col = _mm512_set1_epi32(j);
            __mmask16 active = _mm512_cmple_epi32_mask(left, col) &
                               _mm512_cmple_epi32_mask(col, right);
            __m512i idx = _mm512_castsi128_si512(packed[j-1]);
            __m512i emit = _mm512_cvtepi8_epi32(_mm512_castsi512_si128(
                _mm512_permutexvar_epi8(idx, table)));
            __m512i ins = uniform ? _mm512_set1_epi32(-1) :
                _mm512_cvtepi8_epi32(_mm512_castsi512_si128(
                    _mm512_permutexvar_epi8(idx, insert_table)));
            __m512i m = _mm512_mask_add_epi32(neg, active, diagonal, emit);
            __m512i from_i = _mm512_max_epi32(_mm512_add_epi32(prev_m, mi),
                                              _mm512_add_epi32(prev_i, ii));
            __mmask16 valid = active & _mm512_cmpgt_epi32_mask(
                from_i, _mm512_set1_epi32(NEG_INF / 2));
            prev_i = _mm512_mask_add_epi32(neg, valid, from_i, ins);
            prev_m = m;
            best = _mm512_max_epi32(best, m);
            diagonal = H[j];
            __m512i d = _mm512_mask_mov_epi32(neg, active, D[j]);
            H[j] = _mm512_max_epi32(
                _mm512_max_epi32(_mm512_add_epi32(m, mm), _mm512_add_epi32(prev_i, im)),
                _mm512_max_epi32(_mm512_add_epi32(d, dm), zero));
            D[j] = _mm512_max_epi32(_mm512_add_epi32(m, md), _mm512_add_epi32(d, dd));
        }
    }
    _mm512_storeu_si512(scores, best);
}
#endif

#if HMM_BATCH32 || !HMM_VBMI_LOOKUP
/* Only M can increase a score when transitions and inserts are nonpositive.
 * Negative paths cannot beat the local restart at zero, so signed lower
 * saturation is harmless. Any upper saturation in M requires a wide retry. */
static int supports_narrow(const int8_t* insert, const int32_t* tr) {
    if (tr[0] != 0) return 0;
    for (int i = 1; i < 7; i++)
        if (tr[i] > 0 || tr[i] < -32767) return 0;
    for (int i = 0; i < 20; i++)
        if (insert[i] != -1) return 0;
    return 1;
}

static inline void band_union(int i, int L, int shortest, int longest, int bw, int pad,
                              int* lo, int* hi) {
    /* The unrounded center is linear in target length, so its extrema
     * are at the endpoints. Flooring the two terms separately can move
     * a center by one relative to floor(sum). */
    int a = i * shortest / L + pad;
    int b = i * longest / L;
    *lo = (a < b ? a : b) - bw - 1;
    *hi = (a > b ? a : b) + bw + 1;
    if (*lo < 1) *lo = 1;
    if (*hi > longest) *hi = longest;
}

#endif

#if !HMM_VBMI_LOOKUP
/* Two 16-byte shuffle controls per column, one for letters 0..15 and
 * one for 16..19. This uses the same space as the eight-lane pack.
 * Saturation or an oversized target returns the batch to 32-bit scoring. */
static int hmm_viterbi_words_avx2(
    const int8_t* emit, const int32_t* tr, int L, const uint8_t* const targets[16],
    const int32_t lens[16], int bw, __m256i* H, __m256i* D, uint8_t* packed,
    int32_t* scores
) {
    int shortest = INT16_MAX, longest = 0;
    for (int l = 0; l < 16; ++l) {
        if (lens[l] > INT16_MAX) return 0;
        if (lens[l] < shortest) shortest = lens[l];
        if (lens[l] > longest) longest = lens[l];
    }
    if (!longest) {
        memset(scores, 0, 16 * sizeof(*scores));
        return 1;
    }
    if (bw <= 0 || bw > longest) bw = longest;
    _Alignas(32) uint16_t pad[16], end[16], quot[16], rem[16];
    for (int l = 0; l < 16; ++l) {
        pad[l] = (longest - lens[l])/2;
        end[l] = pad[l] + lens[l];
        quot[l] = lens[l] / L;
        rem[l] = lens[l] % L;
    }
    for (int j = 0; j < longest; ++j) {
        uint8_t* col = packed + 32*j;
        for (int l = 0; l < 16; ++l) {
            int k = j-pad[l];
            uint8_t a = k >= 0 && k < lens[l] ? targets[l][k] : 20;
            col[l] = a < 16 ? a : 0x80;
            col[l+16] = a >= 16 && a < 20 ? a-16 : 0x80;
        }
    }
    const __m256i zero = _mm256_setzero_si256(), one = _mm256_set1_epi16(1);
    const __m256i mi = _mm256_set1_epi16(max2(INT16_MIN, tr[1]-1+tr[3]));
    const __m256i md = _mm256_set1_epi16(max2(INT16_MIN, tr[2]+tr[5]));
    const __m256i ii = _mm256_set1_epi16(1-tr[4]), dd = _mm256_set1_epi16(tr[6]);
    const __m256i divisor = _mm256_set1_epi16(L), width = _mm256_set1_epi16(bw);
    const __m256i quotient = _mm256_load_si256((const __m256i*)quot);
    const __m256i remainder = _mm256_load_si256((const __m256i*)rem);
    const __m256i limit = _mm256_load_si256((const __m256i*)end);
    __m256i center = _mm256_load_si256((const __m256i*)pad);
    const __m256i first = _mm256_add_epi16(center, one);
    memset(H, 0, (longest+1)*sizeof(*H));
    memset(D, 0, (longest+1)*sizeof(*D));
    __m256i best = zero, residual = zero;
    for (int i = 1; i <= L; ++i) {
        residual = _mm256_add_epi16(residual, remainder);
        /* The carry mask is -1 exactly when residual >= L (unsigned). */
        __m256i carry = _mm256_cmpeq_epi16(_mm256_min_epu16(residual, divisor), divisor);
        residual = _mm256_sub_epi16(residual, _mm256_and_si256(carry, divisor));
        center = _mm256_sub_epi16(_mm256_add_epi16(center, quotient), carry);
        __m256i left = _mm256_max_epu16(first, _mm256_subs_epu16(center, width));
        __m256i right = _mm256_min_epu16(limit, _mm256_add_epi16(center, width));
        int lo, hi;
        band_union(i, L, shortest, longest, bw, (longest - shortest) / 2, &lo, &hi);
        const int8_t* row = emit + (i-1)*20;
        const __m128i low = _mm_loadu_si128((const __m128i*)row);
        int32_t last;
        memcpy(&last, row+16, sizeof(last));
        const __m128i high = _mm_cvtsi32_si128(last);
        /* Bias both sides of the unsigned interval test for signed AVX2 compare. */
        __m256i span = _mm256_add_epi16(_mm256_sub_epi16(right, left), _mm256_set1_epi16(INT16_MIN+1));
        __m256i delta = _mm256_sub_epi16(_mm256_set1_epi16(INT16_MIN+lo), left);
        __m256i diagonal = H[lo-1], insertion = zero;
        H[lo-1] = zero;
        for (int j = lo; j <= hi; ++j) {
            const __m128i* col = (const __m128i*)(packed + 32*(j-1));
            __m128i a = _mm_shuffle_epi8(low, _mm_load_si128(col));
            __m128i b = _mm_shuffle_epi8(high, _mm_load_si128(col+1));
            __m256i value = _mm256_cvtepi8_epi16(_mm_or_si128(a, b));
            __m256i active = _mm256_cmpgt_epi16(span, delta);
            delta = _mm256_add_epi16(delta, one);
            __m256i m = _mm256_and_si256(active, _mm256_adds_epi16(diagonal, value));
            best = _mm256_max_epi16(best, m);
            diagonal = H[j];
            __m256i d = D[j];
            H[j] = _mm256_max_epi16(m, _mm256_and_si256(active, _mm256_max_epi16(insertion, d)));
            insertion = _mm256_max_epi16(_mm256_adds_epi16(m, mi), _mm256_subs_epu16(insertion, ii));
            D[j] = _mm256_max_epi16(_mm256_adds_epi16(m, md), _mm256_adds_epi16(d, dd));
        }
    }
    if (_mm256_movemask_epi8(_mm256_cmpeq_epi16(best, _mm256_set1_epi16(INT16_MAX)))) return 0;
    _mm256_storeu_si256((__m256i*)scores, _mm256_cvtepi16_epi32(_mm256_castsi256_si128(best)));
    _mm256_storeu_si256((__m256i*)(scores+8), _mm256_cvtepi16_epi32(_mm256_extracti128_si256(best, 1)));
    return 1;
}
#endif

#if HMM_BATCH32
/* Scan a single outlier across 32 columns instead of padding a target batch.
 * H carries the best transition to the next diagonal match. Fold gap return
 * costs into I and D, as in batch32. Only supports_narrow() models enter. */
static int32_t hmm_viterbi_columns(
    const int8_t* emit, const int8_t* insert, const int32_t* tr, int32_t L,
    const uint8_t* target, int32_t T, int32_t width, int32_t* workspace
) {
    const int bw = width <= 0 || width > T ? T : width;
    const __m512i zero = _mm512_setzero_si512();
    const __m512i open = _mm512_set1_epi16(max2(INT16_MIN, tr[1]-1+tr[3]));
    const __m512i md = _mm512_set1_epi16(max2(INT16_MIN, tr[2]+tr[5]));
    const __m512i dd = _mm512_set1_epi16(tr[6]);
    const int cost = 1-tr[4];
    /* Previous tile's last lane followed by the first 31 of this tile. */
    const __m512i shift = _mm512_set_epi16(62,61,60,59,58,57,56,55,54,53,52,51,50,49,48,47,
                                           46,45,44,43,42,41,40,39,38,37,36,35,34,33,32,31);
    _Alignas(64) int16_t penalties[32];
    for (int l = 0; l < 32; l++)
        penalties[l] = (l+1)*cost > INT16_MAX ? INT16_MAX : (l+1)*cost;
    const __m512i steps = _mm512_load_si512(penalties);
    __m512i best = zero;
    int16_t* H = (int16_t*)workspace;
    int16_t* D = H + T + 1;
    memset(H, 0, 2 * (T + 1) * sizeof(*H));
    for (int i = 1; i <= L; ++i) {
        const int center = i * T / L;
        const int lo = center > bw ? center - bw : 1;
        const int hi = center + bw < T ? center + bw : T;
        const __m512i table = _mm512_maskz_loadu_epi8((1u<<20)-1, emit + (i-1)*20);
        __m512i previous = _mm512_set1_epi16(H[lo-1]), carry = zero;
        H[lo-1] = 0;
        for (int j = lo; j <= hi; j += 32) {
            __mmask32 valid = hi-j >= 31 ? 0xffffffffu : (1u << (hi-j+1)) - 1;
            __m256i letters = _mm256_maskz_loadu_epi8(valid, target+j-1);
            letters = _mm256_min_epu8(letters, _mm256_set1_epi8(20));
            __m512i values = _mm512_permutexvar_epi8(_mm512_castsi256_si512(letters), table);
            __m512i current = _mm512_maskz_loadu_epi16(valid, H+j);
            __m512i diag = _mm512_permutex2var_epi16(previous, shift, current);
            previous = current;
            __m512i m = _mm512_adds_epi16(diag, _mm512_cvtepi8_epi16(_mm512_castsi512_si256(values)));
            best = _mm512_mask_max_epi16(best, valid, best, m);

            /* Prefix maximum of M[k] - (j-k)*cost, followed by the
             * carry from the previous tile. A negative gap cannot beat
             * the local restart, so unsigned saturation is exact. */
            __m512i scan = _mm512_max_epi16(zero, m);
            #pragma GCC unroll 5
            for (int n = 1; n < 32; n *= 2) {
                __m512i left = _mm512_maskz_permutexvar_epi16(0xffffffffu << n,
                    _mm512_sub_epi16(shift, _mm512_set1_epi16(n-1)), scan);
                scan = _mm512_max_epi16(scan,
                    _mm512_subs_epu16(left, _mm512_set1_epi16(penalties[n-1])));
            }
            __m512i last = _mm512_permutexvar_epi16(_mm512_set1_epi16(31), carry);
            scan = _mm512_max_epi16(scan, _mm512_subs_epu16(last, steps));
            __m512i from_i = _mm512_adds_epi16(open, _mm512_permutex2var_epi16(carry, shift, scan));
            carry = scan;
            __m512i d = _mm512_maskz_loadu_epi16(valid, D+j);
            __m512i h = _mm512_max_epi16(_mm512_max_epi16(zero,m), _mm512_max_epi16(from_i,d));
            _mm512_mask_storeu_epi16(H+j, valid, h);
            _mm512_mask_storeu_epi16(D+j, valid,
                _mm512_max_epi16(_mm512_adds_epi16(m,md), _mm512_adds_epi16(d,dd)));
        }
    }
    /* The caller supplies at least 8*(T+1) int32s. Only a match can
     * overflow upward, so retry saturated results in the scalar kernel. */
    if (_mm512_cmpeq_epi16_mask(best, _mm512_set1_epi16(INT16_MAX))) {
        int n = T+1;
        return hmm_viterbi_one(emit, insert, tr, L, target, T, width, 0,
            workspace, workspace+n, workspace+2*n, workspace+3*n, workspace+4*n, workspace+5*n);
    }
    return _mm512_reduce_max_epi32(_mm512_max_epi32(
        _mm512_and_si512(best, _mm512_set1_epi32(0xffff)), _mm512_srli_epi32(best, 16)));
}

enum { MAX_PLANNED_TARGETS = 256 };

/* Centering once leaves a mean spread of |i/L - 1/2| times the length
 * spread, about one quarter. Byte batches can recenter during scoring:
 * estimate six blocks, between the short and long profile cases. Costs
 * are in half columns. The plan changes grouping, never per-pair bands. */
static void plan_batches(const int32_t* pairs, const int32_t* lengths,
                         int n, int bw, int lanes, uint8_t* plan) {
    int64_t cost[MAX_PLANNED_TARGETS + 1];
    cost[n] = 0;
    for (int i = n-1; i >= 0; --i) {
        int64_t first = lengths[pairs[2*i+1]];
        /* An isolated target uses one 32-column scan per block instead
         * of 32 inter-target steps. Charge extra for the gap scan and
         * round the estimated band up to a whole block. */
        int64_t blocks = (2LL*bw + 32) / 32;
        int64_t best = cost[i+1] + 6*blocks;
        plan[i] = 1;
        for (int j = i+1; j < n && j < i+lanes; ++j) {
            int64_t last = lengths[pairs[2*j+1]];
            int divisor = j-i >= 32 ? 12 : 2;
            int64_t value = cost[j+1] + (last - first)/divisor + 4LL*bw + 2;
            if (value <= best) {
                best = value;
                plan[i] = j-i+1;
            }
        }
        cost[i] = best;
    }
}

/* Transpose two 16 x 16 byte tiles in parallel. Each unpack doubles the
 * number of adjacent targets grouped together at the same position.
 * The band mask excludes both leading and trailing padding. */
static inline void pack_target_columns(
    const uint8_t* const targets[32], const int32_t lens[32],
    int32_t shortest, int32_t longest, const uint16_t pad[32], __m256i* packed
) {
    int common_start = 0;
    for (int l = 0; l < 32; ++l)
        common_start = max2(common_start, pad[l]);
    int32_t base = 0;
    for (; base + 16 <= longest; base += 16) {
        __m256i rows[16], next[16];
        if (base >= common_start && base + 16 <= common_start + shortest) {
            for (int l = 0; l < 16; ++l) {
                __m128i a = _mm_loadu_si128((const __m128i*)(targets[l] + (base - pad[l])));
                __m128i b = _mm_loadu_si128((const __m128i*)(targets[16+l] + (base - pad[16+l])));
                rows[l] = _mm256_inserti128_si256(_mm256_castsi128_si256(a), b, 1);
            }
        } else {
            __m128i block[32];
            for (int l = 0; l < 32; ++l) {
                int off = base - pad[l];
                if (off < 0) {
                    /* Do not form a pointer before the start of a target. */
                    block[l] = _mm_setzero_si128();
                    if (off > -16 && lens[l] > 0) {
                        int n = lens[l] < 16 + off ? lens[l] : 16 + off;
                        memcpy((uint8_t*)&block[l] + (-off), targets[l], n);
                    }
                } else {
                    int left = lens[l] - off;
                    block[l] = left <= 0 ? _mm_setzero_si128() :
                        _mm_maskz_loadu_epi8(left >= 16 ? 0xffff : (1u << left)-1, targets[l] + off);
                }
            }
            for (int l = 0; l < 16; ++l)
                rows[l] = _mm256_inserti128_si256(_mm256_castsi128_si256(block[l]), block[l+16], 1);
        }
        for (int l = 0; l < 8; ++l) {
            next[2*l] = _mm256_unpacklo_epi8(rows[2*l], rows[2*l+1]);
            next[2*l+1] = _mm256_unpackhi_epi8(rows[2*l], rows[2*l+1]);
        }
        for (int s = 0; s < 16; s += 4) {
            for (int l = 0; l < 2; ++l) {
                rows[s+2*l] = _mm256_unpacklo_epi16(next[s+l], next[s+l+2]);
                rows[s+2*l+1] = _mm256_unpackhi_epi16(next[s+l], next[s+l+2]);
            }
        }
        for (int s = 0; s < 16; s += 8) {
            for (int l = 0; l < 4; ++l) {
                next[s+2*l] = _mm256_unpacklo_epi32(rows[s+l], rows[s+l+4]);
                next[s+2*l+1] = _mm256_unpackhi_epi32(rows[s+l], rows[s+l+4]);
            }
        }
        for (int l = 0; l < 8; ++l) {
            rows[2*l] = _mm256_unpacklo_epi64(next[l], next[l+8]);
            rows[2*l+1] = _mm256_unpackhi_epi64(next[l], next[l+8]);
        }
        for (int l = 0; l < 16; ++l)
            packed[base+l] = _mm256_min_epu8(rows[l], _mm256_set1_epi8(20));
    }
    for (int32_t j = base; j < longest; ++j) {
        uint8_t letters[32];
        for (int l = 0; l < 32; ++l) {
            int off = j - pad[l];
            letters[l] = off >= 0 && off < lens[l] && targets[l][off] < 20 ? targets[l][off] : 20;
        }
        packed[j] = _mm256_loadu_si256((const __m256i*)letters);
    }
}

/* Each lane keeps its original band in translated target coordinates.
 * Share the geometry and packing between the word and byte kernels. */
typedef struct {
    __m512i first, limit, quotient, remainder, center, residual;
} Band32;

static inline Band32 prepare_band(
    const uint8_t* const targets[32], const int32_t lens[32], int32_t L,
    int32_t shortest, int32_t longest, __m256i* packed, int blocks
) {
    _Alignas(64) uint16_t pad[32], ends[32], quotients[32], remainders[32];
    for (int l = 0; l < 32; l++) {
        pad[l] = (longest - lens[l]) / (2*blocks);
        ends[l] = pad[l] + lens[l];
        quotients[l] = lens[l] / L;
        remainders[l] = lens[l] % L;
    }
    pack_target_columns(targets, lens, shortest, longest, pad, packed);
    const __m512i start = _mm512_load_si512(pad);
    return (Band32){
        .first = _mm512_add_epi16(start, _mm512_set1_epi16(1)),
        .limit = _mm512_load_si512(ends),
        .quotient = _mm512_load_si512(quotients),
        .remainder = _mm512_load_si512(remainders),
        .center = start, .residual = _mm512_setzero_si512()
    };
}

static inline void advance_band(Band32* band, __m512i divisor, __m512i width,
                                __m512i* left, __m512i* right) {
    /* pad + floor(i*T/L) exactly. The largest unsigned residual sum is
     * 2*(L-1), which fits because L is bounded by INT16_MAX. */
    band->residual = _mm512_add_epi16(band->residual, band->remainder);
    __mmask32 carry = _mm512_cmpge_epu16_mask(band->residual, divisor);
    band->residual = _mm512_mask_sub_epi16(band->residual, carry, band->residual, divisor);
    band->center = _mm512_add_epi16(band->center, band->quotient);
    band->center = _mm512_mask_add_epi16(band->center, carry, band->center, _mm512_set1_epi16(1));
    *left = _mm512_max_epu16(band->first, _mm512_subs_epu16(band->center, width));
    *right = _mm512_min_epu16(band->limit, _mm512_add_epi16(band->center, width));
}

/* At the midpoint x of each row block, pad each target by floor(x*(Tmax-T)).
 * As x advances, all lanes move right or stay put. Shift the letters and
 * live DP columns in place, from right to left, one bit of the distance
 * at a time. A target's own coordinates and band never change. */
static void recenter_bytes(Band32 bands[2], const int32_t lens[64], int longest,
                           int shortest, int block, int blocks, int lo, int hi,
                           __m512i* H, __m512i* D, __m512i* packed) {
    __m512i shift[2];
    for (int h = 0; h < 2; ++h) {
        _Alignas(64) uint16_t first[32];
        for (int l = 0; l < 32; ++l)
            first[l] = 1 + (longest - lens[32*h+l]) * (2*block+1) / (2*blocks);
        __m512i next = _mm512_load_si512(first);
        shift[h] = _mm512_sub_epi16(next, bands[h].first);
        bands[h].first = next;
        bands[h].limit = _mm512_add_epi16(bands[h].limit, shift[h]);
        bands[h].center = _mm512_add_epi16(bands[h].center, shift[h]);
    }
    const int max_shift = (longest - shortest + blocks-1) / blocks;
    const __m512i zero = _mm512_set1_epi8(INT8_MIN);
    for (int bit = 1; bit <= max_shift; bit *= 2) {
        __m512i mask = _mm512_set1_epi16(bit);
        __mmask64 lanes = _mm512_test_epi16_mask(shift[0], mask) |
                          ((uint64_t)_mm512_test_epi16_mask(shift[1], mask) << 32);
        if (!lanes) continue;
        hi = hi + bit < longest ? hi + bit : longest;
        int j = hi;
        for (; j >= lo + bit; --j) {
            _mm512_mask_storeu_epi8(H+j, lanes, H[j-bit]);
            _mm512_mask_storeu_epi8(D+j, lanes, D[j-bit]);
        }
        for (; j >= lo; --j) {
            _mm512_mask_storeu_epi8(H+j, lanes, zero);
            _mm512_mask_storeu_epi8(D+j, lanes, zero);
        }
        /* No lane reads a letter left of its previous band again. */
        for (j = longest-1; j >= lo-1 + bit; --j)
            _mm512_mask_storeu_epi8(packed+j, lanes, packed[j-bit]);
    }
}

/* Scores 0..255 are represented as signed bytes -128..127.
 * Negative paths cannot beat a local restart. Any lane reaching the
 * upper limit is recomputed independently, including exact ties. */
static int hmm_viterbi_batch64(
    const int8_t* match_emit, const int8_t* insert, const int32_t* tr, int32_t L,
    const uint8_t* const targets[64], const int32_t lens[64], int shortest, int longest,
    int bw, __m512i* H, __m512i* D, __m512i* packed, int count, int32_t* scores
) {
    /* Use the not-yet-initialized score rows for two temporary half-tiles. */
    __m256i* lower = (__m256i*)H;
    __m256i* upper = (__m256i*)D;
    Band32 bands[2];
    /* Amortize relocation over enough rows and skipped columns. */
    const int blocks = L < 80 || longest-shortest < 48 || bw >= longest ? 1 :
                       L < 320 ? 4 : 8;
    bands[0] = prepare_band(targets, lens, L, shortest, longest, lower, blocks);
    bands[1] = prepare_band(targets+32, lens+32, L, shortest, longest, upper, blocks);
    for (int j = 0; j < longest; ++j)
        packed[j] = _mm512_inserti64x4(_mm512_castsi256_si512(lower[j]), upper[j], 1);
    const __m512i zero = _mm512_set1_epi8(INT8_MIN);
    const __m512i mi = _mm512_set1_epi8(tr[1]-1+tr[3]), md = _mm512_set1_epi8(tr[2]+tr[5]);
    const __m512i ii = _mm512_set1_epi8(tr[4]-1), dd = _mm512_set1_epi8(tr[6]);
    const __m512i divisor = _mm512_set1_epi16(L), width = _mm512_set1_epi16(bw);
    const uint64_t valid = UINT64_MAX >> (64-count);
    memset(H, 0x80, (longest+1)*sizeof(*H));
    memset(D, 0x80, (longest+1)*sizeof(*D));
    __m512i best = zero;
    int block = 0, last_row = L / blocks, pad = (longest - shortest) / (2*blocks);
    int lo = 1, hi = 0;
    for (int i = 1; i <= L; ++i) {
        if (i > last_row) {
            ++block;
            recenter_bytes(bands, lens, longest, shortest, block, blocks, lo, hi, H, D, packed);
            last_row = (block+1) * L / blocks;
            pad = (longest - shortest) * (2*block+1) / (2*blocks);
        }
        __m512i left[2], right[2];
        for (int h = 0; h < 2; ++h)
            advance_band(&bands[h], divisor, width, &left[h], &right[h]);
        band_union(i, L, shortest, longest, bw, pad, &lo, &hi);
        const __m512i table = _mm512_maskz_loadu_epi8((1u<<20)-1, match_emit + (size_t)(i-1)*20);
        __m512i diagonal = H[lo-1], insertion = zero;
        H[lo-1] = zero;
        /* Clip the half-open intervals to 255-column tiles. This keeps
         * both endpoints representable in bytes, even for long targets.
         * Carry the DP state unchanged across tile boundaries. */
        for (int base = lo; base <= hi; base += 255) {
            __m512i offset = _mm512_set1_epi16(base);
            __m256i starts[2], stops[2];
            for (int h = 0; h < 2; ++h) {
                __m512i end = _mm512_add_epi16(right[h], _mm512_set1_epi16(1));
                starts[h] = _mm512_cvtusepi16_epi8(_mm512_subs_epu16(left[h], offset));
                stops[h] = _mm512_cvtusepi16_epi8(_mm512_subs_epu16(end, offset));
            }
            __m512i start = _mm512_inserti64x4(_mm512_castsi256_si512(starts[0]), starts[1], 1);
            __m512i stop = _mm512_inserti64x4(_mm512_castsi256_si512(stops[0]), stops[1], 1);
            __m512i span = _mm512_sub_epi8(stop, start);
            __m512i delta = _mm512_sub_epi8(_mm512_setzero_si512(), start);
            int last = base+254 < hi ? base+254 : hi;
            for (int j = base; j <= last; ++j) {
                __mmask64 active = _mm512_cmplt_epu8_mask(delta, span);
                delta = _mm512_add_epi8(delta, _mm512_set1_epi8(1));
                __m512i emit = _mm512_permutexvar_epi8(packed[j-1], table);
                __m512i m = _mm512_mask_adds_epi8(zero, active, diagonal, emit);
                best = _mm512_max_epi8(best, m);
                diagonal = H[j];
                __m512i d = D[j];
                H[j] = _mm512_max_epi8(m, _mm512_mask_max_epi8(zero, active, insertion, d));
                insertion = _mm512_max_epi8(_mm512_adds_epi8(m, mi), _mm512_adds_epi8(insertion, ii));
                D[j] = _mm512_max_epi8(_mm512_adds_epi8(m, md), _mm512_adds_epi8(d, dd));
            }
        }
        /* Many independent retries cost more than a word batch. Stop
         * early and replan this profile at 32 lanes in that case. */
        if ((i & 31) == 0 || i == L) {
            __mmask64 saturated = _mm512_cmpeq_epi8_mask(best, _mm512_set1_epi8(INT8_MAX));
            if (__builtin_popcountll(saturated & valid) >= 12) return 0;
        }
    }
    _Alignas(64) int8_t result[64];
    _mm512_store_si512(result, best);
    for (int l = 0; l < count; ++l) {
        scores[l] = result[l] < INT8_MAX ? result[l] - INT8_MIN :
            hmm_viterbi_columns(match_emit, insert, tr, L, targets[l], lens[l], bw, (int32_t*)H);
    }
    return 1;
}

static int hmm_viterbi_batch32(
    const int8_t* match_emit, const int32_t* tr, int32_t L,
    const uint8_t* const targets[32], const int32_t lens[32], int shortest, int longest,
    int bw, __m512i* H, __m512i* D, __m256i* packed, int32_t* scores
) {
    Band32 band = prepare_band(targets, lens, L, shortest, longest, packed, 1);
    const __m512i zero = _mm512_setzero_si512();
    /* Carry I and D with their return-to-match costs already included.
     * A combined penalty below INT16_MIN cannot beat the local restart
     * even from INT16_MAX; clamp rather than wrap it on conversion. */
    const __m512i mi = _mm512_set1_epi16(max2(INT16_MIN, tr[1]-1+tr[3]));
    const __m512i md = _mm512_set1_epi16(max2(INT16_MIN, tr[2]+tr[5]));
    const __m512i ii_cost = _mm512_set1_epi16(1-tr[4]), dd = _mm512_set1_epi16(tr[6]);
    const __m512i divisor = _mm512_set1_epi16(L), width = _mm512_set1_epi16(bw);
    memset(H, 0, (longest+1)*sizeof(*H));
    memset(D, 0, (longest+1)*sizeof(*D));
    __m512i best = zero;
    for (int32_t i = 1; i <= L; i++) {
        __m512i left, right;
        advance_band(&band, divisor, width, &left, &right);
        int lo, hi;
        band_union(i, L, shortest, longest, bw, (longest - shortest) / 2, &lo, &hi);
        const __m512i table = _mm512_maskz_loadu_epi8((1u<<20)-1, match_emit + (size_t)(i-1)*20);
        __m512i diagonal = H[lo-1], insertion = zero;
        H[lo-1] = zero;
        /* Test left <= j <= right with one unsigned comparison per cell.
         * Before entry, j-left wraps above every possible span (<=32767).
         * An empty target has right+1 == left and never becomes active. */
        const __m512i one = _mm512_set1_epi16(1);
        const __m512i span = _mm512_sub_epi16(_mm512_add_epi16(right, one), left);
        __m512i delta = _mm512_sub_epi16(_mm512_set1_epi16(lo), left);
        for (int32_t j = lo; j <= hi; j++) {
            __mmask32 active = _mm512_cmplt_epu16_mask(delta, span);
            delta = _mm512_add_epi16(delta, one);
            __m512i idx = _mm512_castsi256_si512(packed[j-1]);
            __m512i emit = _mm512_cvtepi8_epi16(_mm512_castsi512_si256(
                _mm512_permutexvar_epi8(idx, table)));
            __m512i m = _mm512_maskz_adds_epi16(active, diagonal, emit);
            best = _mm512_max_epi16(best, m);
            diagonal = H[j];
            __m512i d = D[j];
            /* Gaps cannot recover a loss before band entry or re-enter
             * after exit. Mask their joint contribution only once. */
            H[j] = _mm512_max_epi16(m,
                                    _mm512_maskz_max_epi16(active, insertion, d));
            /* Prepare I for the next column from this match. Unsigned
             * saturation clamps the extension to the local restart. */
            insertion = _mm512_max_epi16(_mm512_adds_epi16(m, mi),
                                         _mm512_subs_epu16(insertion, ii_cost));
            D[j] = _mm512_max_epi16(_mm512_adds_epi16(m, md), _mm512_adds_epi16(d, dd));
        }
    }
    if (_mm512_cmpeq_epi16_mask(best, _mm512_set1_epi16(INT16_MAX))) return 0;
    _mm512_storeu_si512(scores, _mm512_cvtepi16_epi32(_mm512_castsi512_si256(best)));
    _mm512_storeu_si512(scores+16, _mm512_cvtepi16_epi32(_mm512_extracti64x4_epi64(best, 1)));
    return 1;
}
#endif

/* Consecutive pairs share a profile. Use up to 64 lanes when available for
 * division mode, then 8 for remaining full groups and scalar for tails.
 * Each lane uses the scalar kernel's band-width and short-pair rules.
 */
static void batch_hmm_viterbi_multipair_avx2_impl(
    const int8_t*   flat_match_emit,
    const int8_t*   insert_emit,
    const int32_t*  transitions,
    const int64_t*  prof_offsets,
    const int32_t*  prof_lengths,
    const uint8_t*  target_flat,
    const int64_t*  target_offsets,
    const int32_t*  target_lengths,
    const int32_t*  pairs,             /* MUST be sorted by pairs[*,0] */
    int32_t         M,
    int32_t         band_width,
    int32_t*        out_scores,
    int32_t         center_recurrence
) {
    /* Determine max target length across all pairs for workspace sizing */
    int32_t max_T_all = 0;
    int32_t max_L_all = 0;
    for (int32_t p = 0; p < M; p++) {
        int32_t ti = pairs[p * 2 + 1];
        int32_t qi = pairs[p * 2];
        if (target_lengths[ti] > max_T_all) max_T_all = target_lengths[ti];
        if (prof_lengths[qi] > max_L_all) max_L_all = prof_lengths[qi];
    }
    int32_t ws_T = max_T_all + 2;

    int32_t n_threads_actual = 1;
    #pragma omp parallel
    {
        #pragma omp single
        n_threads_actual = omp_get_num_threads();
    }

    /* Align each row to 64 bytes. The 16-lane path reuses two pairs of
     * adjacent AVX2 rows, so no separate wide workspace is needed. */
    const size_t stride = ((size_t)ws_T + 1) & ~(size_t)1;
#if HMM_BATCH32 || !HMM_VBMI_LOOKUP
    const int narrow = !center_recurrence && supports_narrow(insert_emit, transitions);
#endif
#if HMM_BATCH32
    /* All folded transition costs must fit a signed byte. */
    const int lanes = narrow && transitions[1]-1+transitions[3] >= INT8_MIN &&
        transitions[2]+transitions[5] >= INT8_MIN && transitions[4]-1 >= INT8_MIN &&
        transitions[6] >= INT8_MIN ? 64 : 32;
#endif
    __m256i** ws = (__m256i**)calloc(n_threads_actual * 6, sizeof(__m256i*));
    int32_t** packs = (int32_t**)calloc(n_threads_actual, sizeof(int32_t*));
    for (int32_t t = 0; t < n_threads_actual; t++) {
        ws[t * 6] = (__m256i*)aligned_alloc(64, 6 * stride * sizeof(__m256i));
        for (int32_t s = 1; s < 6; s++)
            ws[t * 6 + s] = ws[t * 6] + s * stride;
        packs[t] = (int32_t*)aligned_alloc(64, stride * 8 * sizeof(int32_t));
    }

    /* Pre-scan: collect (run_start, run_end) pairs so OpenMP can
     * parallelize in canonical form. */
    int32_t max_runs = M + 1;
    int32_t* run_starts = (int32_t*)malloc(max_runs * sizeof(int32_t));
    int32_t n_runs = 0;
    {
        int32_t s = 0;
        while (s < M) {
            run_starts[n_runs++] = s;
            int32_t qi = pairs[s * 2];
            int32_t e = s + 1;
            int32_t end = M;
#if HMM_BATCH32
            /* Expansion can assign thousands of candidates to one profile.
             * Split sorted runs at the planner bound so these pairs can
             * still use narrow batches, and share the work across threads. */
            if (narrow && band_width > 0 && M-s > MAX_PLANNED_TARGETS)
                end = s + MAX_PLANNED_TARGETS;
#endif
            while (e < end && pairs[e * 2] == qi) e++;
            s = e;
        }
        run_starts[n_runs] = M;  /* sentinel */
    }

    #pragma omp parallel num_threads(n_threads_actual)
    {
        int32_t tid = omp_get_thread_num();
        __m256i* Mp = ws[tid * 6 + 0];
        __m256i* Mc = ws[tid * 6 + 1];
        __m256i* Ip = ws[tid * 6 + 2];
        __m256i* Ic = ws[tid * 6 + 3];
        __m256i* Dp = ws[tid * 6 + 4];
        __m256i* Dc = ws[tid * 6 + 5];
        int32_t* pack = packs[tid];

        #pragma omp for schedule(dynamic, 4)
        for (int32_t ri = 0; ri < n_runs; ri++) {
            int32_t run_start = run_starts[ri];
            int32_t run_end = run_starts[ri + 1];
            int32_t qi = pairs[run_start * 2];

            int32_t L = prof_lengths[qi];
            int64_t p_off = prof_offsets[qi];
            const int8_t* emit = flat_match_emit + p_off * 20;

            int32_t g = run_start;
#if HMM_BATCH32
            if (narrow && L > 50 && L <= INT16_MAX) {
                uint8_t plan[MAX_PLANNED_TARGETS];
                int planned = band_width > 0 && run_end - g <= MAX_PLANNED_TARGETS;
                if (planned)
                    plan_batches(pairs + 2*g, target_lengths, run_end-g, band_width, lanes, plan);
                while (run_end - g >= 3) {
                    const uint8_t* tgt[64];
                    int32_t tlens[64], tail_scores[32];
                    int count = planned ? plan[g-run_start] : 32;
                    if (count > run_end-g) break;
                    if (count == 1) {
                        int32_t ti = pairs[2*g+1];
                        if (target_lengths[ti] > INT16_MAX) break;
                        out_scores[g] = hmm_viterbi_columns(emit, insert_emit, transitions, L,
                            target_flat + target_offsets[ti], target_lengths[ti], band_width,
                            (int32_t*)Mp);
                        g++;
                        continue;
                    }
                    /* Pad only the last lanes. The extra copies never
                     * contribute to the output or extend the union. */
                    int width = count > 32 ? 64 : 32;
                    int shortest = INT16_MAX, longest = 0;
                    for (int l = 0; l < width; ++l) {
                        int32_t ti = pairs[(g + (l < count ? l : count-1)) * 2 + 1];
                        tgt[l] = target_flat + target_offsets[ti];
                        tlens[l] = target_lengths[ti];
                        if (tlens[l] < shortest) shortest = tlens[l];
                        if (tlens[l] > longest) longest = tlens[l];
                    }
                    if (longest > INT16_MAX) break;
                    int bw = band_width <= 0 || band_width > longest ? longest : band_width;
                    if (!longest) {
                        memset(out_scores+g, 0, count*sizeof(int32_t));
                    } else if (count > 32) {
                        /* Each adjacent pair of AVX2 rows holds one
                         * aligned AVX-512 row: H, D and packed letters. */
                        if (!hmm_viterbi_batch64(emit, insert_emit, transitions, L, tgt, tlens,
                            shortest, longest, bw, (__m512i*)Mp, (__m512i*)Ip, (__m512i*)Dp,
                            count, out_scores+g)) {
                            plan_batches(pairs + 2*g, target_lengths, run_end-g, band_width,
                                         32, plan + (g-run_start));
                            continue;
                        }
                    } else {
                        if (!hmm_viterbi_batch32(emit, transitions, L, tgt, tlens, shortest, longest,
                                bw, (__m512i*)Mp, (__m512i*)Ip, (__m256i*)pack,
                                count == 32 ? out_scores+g : tail_scores)) break;
                        if (count < 32)
                            memcpy(out_scores+g, tail_scores, count * sizeof(int32_t));
                    }
                    g += count;
                }
            }
#endif
#if !HMM_VBMI_LOOKUP
            if (narrow && L > 50 && L <= INT16_MAX) {
                for (; g + 16 <= run_end; g += 16) {
                    const uint8_t* tgt[16];
                    int32_t tlens[16];
                    for (int l = 0; l < 16; ++l) {
                        int ti = pairs[(g+l)*2+1];
                        tgt[l] = target_flat + target_offsets[ti];
                        tlens[l] = target_lengths[ti];
                    }
                    if (!hmm_viterbi_words_avx2(emit, transitions, L, tgt, tlens, band_width,
                                                 Mp, Ip, (uint8_t*)pack, out_scores+g)) break;
                }
            }
#endif
#if HMM_BATCH16
            if (!center_recurrence) {
                for (; g + 16 <= run_end; g += 16) {
                    const uint8_t* tgt[16];
                    int32_t tlens[16];
                    for (int l = 0; l < 16; l++) {
                        int32_t ti = pairs[(g + l) * 2 + 1];
                        tgt[l] = target_flat + target_offsets[ti];
                        tlens[l] = target_lengths[ti];
                    }
                    hmm_viterbi_batch16(emit, insert_emit, transitions, L, tgt, tlens,
                        band_width, (__m512i*)Mp, (__m512i*)Ip, (__m128i*)pack, out_scores+g);
                }
            }
#endif
            for (; g + 8 <= run_end; g += 8) {
                const uint8_t* tgt[8];
                int32_t tlens[8];
                for (int l = 0; l < 8; l++) {
                    int32_t ti = pairs[(g + l) * 2 + 1];
                    tgt[l] = target_flat + target_offsets[ti];
                    tlens[l] = target_lengths[ti];
                }
                int32_t group_scores[8];
                hmm_viterbi_batch8_avx2(
                    emit, insert_emit, transitions, L,
                    tgt, tlens, band_width,
                    Mp, Mc, Ip, Ic, Dp, Dc, pack, group_scores, center_recurrence);
                for (int l = 0; l < 8; l++) out_scores[g + l] = group_scores[l];
            }
            /* Tail <8 pairs: scalar fallback. Uses a small scratch via
             * the existing single-pair function.                          */
            if (g < run_end) {
                int32_t* sMp = (int32_t*)Mp; int32_t* sMc = (int32_t*)Mc;
                int32_t* sIp = (int32_t*)Ip; int32_t* sIc = (int32_t*)Ic;
                int32_t* sDp = (int32_t*)Dp; int32_t* sDc = (int32_t*)Dc;
                /* Each __m256i is 8 int32s — we reuse the storage as
                 * scalar int32 arrays of size ws_T * 8. That's plenty. */
                for (; g < run_end; g++) {
                    int32_t ti = pairs[g * 2 + 1];
                    int32_t t_len = target_lengths[ti];
                    int64_t t_off = target_offsets[ti];
#if HMM_BATCH32
                    if (narrow && L > 50 && L <= INT16_MAX && t_len > 0 && t_len <= INT16_MAX) {
                        out_scores[g] = hmm_viterbi_columns(emit, insert_emit, transitions, L, target_flat + t_off,
                                                            t_len, band_width, sMp);
                        continue;
                    }
#endif
                    out_scores[g] = hmm_viterbi_one(
                        emit, insert_emit, transitions, L,
                        target_flat + t_off, t_len,
                        band_width, 0,
                        sMp, sMc, sIp, sIc, sDp, sDc);
                }
            }
        }
    }
    free(run_starts);

    for (int32_t t = 0; t < n_threads_actual; t++) {
        free(ws[t * 6]);
        free(packs[t]);
    }
    free(ws); free(packs);
}

void batch_hmm_viterbi_multipair_avx2_c(
    const int8_t* flat_match_emit, const int8_t* insert_emit, const int32_t* transitions,
    const int64_t* prof_offsets, const int32_t* prof_lengths,
    const uint8_t* target_flat, const int64_t* target_offsets, const int32_t* target_lengths,
    const int32_t* pairs, int32_t M, int32_t band_width, int32_t* out_scores
) {
    batch_hmm_viterbi_multipair_avx2_impl(flat_match_emit, insert_emit, transitions,
        prof_offsets, prof_lengths, target_flat, target_offsets, target_lengths,
        pairs, M, band_width, out_scores, 0);
}

void batch_hmm_viterbi_multipair_recurrence_c(
    const int8_t* flat_match_emit, const int8_t* insert_emit, const int32_t* transitions,
    const int64_t* prof_offsets, const int32_t* prof_lengths,
    const uint8_t* target_flat, const int64_t* target_offsets, const int32_t* target_lengths,
    const int32_t* pairs, int32_t M, int32_t band_width, int32_t* out_scores
) {
    batch_hmm_viterbi_multipair_avx2_impl(flat_match_emit, insert_emit, transitions,
        prof_offsets, prof_lengths, target_flat, target_offsets, target_lengths,
        pairs, M, band_width, out_scores, 1);
}

#endif /* HMM_HAVE_AVX2 */
