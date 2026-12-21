/*
 * Banded Needleman-Wunsch pairwise aligner with traceback.
 *
 * Used as an in-tree MAFFT replacement for center-star MSA construction
 * during Pass 3 profile building. Only needs to be fast enough for
 * thousands of short-ish pairs; quality matters more than raw speed since
 * the results feed PSSM construction.
 *
 * Build:
 *   gcc -O3 -march=native -fopenmp -shared -fPIC -o pair_align.so pair_align.c
 *
 * Interface:
 *   batch_pair_align_c(
 *       seqs_flat, seq_offsets, seq_lengths,      # all sequences
 *       sub_matrix,                                # 20x20 int8
 *       gap_open, gap_extend,                     # int32
 *       pairs, M,                                  # (M,2) query_idx, target_idx
 *       band_width,                                # int32 (0 = full DP)
 *       out_align_a, out_align_b,                 # (M * max_align_len) uint8
 *                                                  #  values 0-19 AA, 20 gap
 *       out_align_lens,                           # (M,) int32 alignment length
 *       max_align_len                             # capacity
 *   )
 *
 * Returns alignment pair for each input pair: out_align_a[m, :L] and
 * out_align_b[m, :L] are parallel strings of length L = out_align_lens[m].
 * Gap is 20.
 */

#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <omp.h>

void pair_align_set_num_threads(int32_t n) {
    omp_set_num_threads(n);
}

#define NEG_INF (-1000000)

/* Traceback directions */
#define TB_STOP 0
#define TB_DIAG 1   /* match/mismatch */
#define TB_UP   2   /* gap in seq b (consume seq a) */
#define TB_LEFT 3   /* gap in seq a (consume seq b) */

#if defined(__AVX512F__) && defined(__AVX512BW__) && defined(__AVX512VL__)
#include <immintrin.h>
#define PA_DIAGONALS 1

/* Store the traceback compactly in order of increasing i+j, then j.
 * Subtract the two triangles beyond the edges of the rectangle. */
static inline int64_t triangle(int64_t x) {
    return x > 0 ? x * (x + 1) / 2 : 0;
}

static inline int64_t diag_base(int32_t d, int32_t la, int32_t lb) {
    return triangle(d) - triangle(d-la-1) - triangle(d-lb-1) - (d > la ? d-la : 0);
}

static int32_t fill_diagonals(
    const uint8_t* a, int32_t la, const uint8_t* b, int32_t lb,
    const int8_t* matrix, int32_t gap_open, int32_t gap_extend,
    int32_t* workspace, uint8_t* tb
) {
    int32_t scores[400];
    for (int k = 0; k < 400; ++k) scores[k] = matrix[k];
    const __m512i opening = _mm512_set1_epi32(gap_open);
    const __m512i extend = _mm512_set1_epi32(gap_extend);
    const __m512i twenty = _mm512_set1_epi32(20);
    const __m128i rev = _mm_set_epi8(0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15);
    int32_t* prev = workspace;
    int32_t* curr = workspace + lb + 1;
    uint8_t* above = tb;
    prev[0] = 0;
    tb[0] = TB_STOP;
    for (int32_t d = 1; d <= la + lb; ++d) {
        uint8_t* dirs = tb + diag_base(d, la, lb);
        int32_t lo = d > la ? d-la : 1;
        int32_t j = d > lb ? lb : d-1;
        /* Sweep right to left: curr[j-1] still holds the score two
         * diagonals back. Ties favor diagonal, then up, then left. */
        for (; j-lo >= 15; j -= 16) {
            int32_t k = j-15;
            __m128i x = _mm_shuffle_epi8(_mm_loadu_si128((const __m128i*)(a+(d-j-1))), rev);
            __m512i qa = _mm512_cvtepu8_epi32(x);
            __m512i qb = _mm512_cvtepu8_epi32(_mm_loadu_si128((const __m128i*)(b+k-1)));
            __mmask16 known = _mm512_cmplt_epi32_mask(_mm512_max_epi32(qa, qb), twenty);
            __m512i idx = _mm512_add_epi32(_mm512_mullo_epi32(qa, twenty), qb);
            __m512i sub = _mm512_mask_i32gather_epi32(_mm512_setzero_si512(), known, idx, scores, 4);
            __m512i best = _mm512_add_epi32(_mm512_loadu_si512(curr+k-1), sub);
            __mmask16 u = _mm_cmpeq_epi8_mask(_mm_loadu_si128((const __m128i*)(above+k)),
                                               _mm_set1_epi8(TB_UP));
            __mmask16 l = _mm_cmpeq_epi8_mask(_mm_loadu_si128((const __m128i*)(above+k-1)),
                                               _mm_set1_epi8(TB_LEFT));
            __m512i up = _mm512_add_epi32(_mm512_loadu_si512(prev+k),
                                          _mm512_mask_blend_epi32(u, opening, extend));
            __m512i left = _mm512_add_epi32(_mm512_loadu_si512(prev+k-1),
                                            _mm512_mask_blend_epi32(l, opening, extend));
            __m128i dir = _mm_mask_blend_epi8(_mm512_cmpgt_epi32_mask(up, best),
                                               _mm_set1_epi8(TB_DIAG), _mm_set1_epi8(TB_UP));
            best = _mm512_max_epi32(best, up);
            dir = _mm_mask_mov_epi8(dir, _mm512_cmpgt_epi32_mask(left, best), _mm_set1_epi8(TB_LEFT));
            _mm512_storeu_si512(curr+k, _mm512_max_epi32(best, left));
            _mm_storeu_si128((__m128i*)(dirs+k), dir);
        }
        for (; j >= lo; --j) {
            int x = a[d-j-1], y = b[j-1];
            int best = curr[j-1] + (x < 20 && y < 20 ? matrix[x*20+y] : 0);
            int up = prev[j] + (above[j] == TB_UP ? gap_extend : gap_open);
            int left = prev[j-1] + (above[j-1] == TB_LEFT ? gap_extend : gap_open);
            uint8_t dir = TB_DIAG;
            if (up > best) { best = up; dir = TB_UP; }
            if (left > best) { best = left; dir = TB_LEFT; }
            curr[j] = best;
            dirs[j] = dir;
        }
        if (d <= la) { curr[0] = gap_open + (d-1)*gap_extend; dirs[0] = TB_UP; }
        if (d <= lb) { curr[d] = gap_open + (d-1)*gap_extend; dirs[d] = TB_LEFT; }
        int32_t* swap = prev;
        prev = curr;
        curr = swap;
        above = dirs;
    }
    return prev[lb];
}
#else
#define PA_DIAGONALS 0
#endif

static int32_t fill_rows(
    const uint8_t*  seq_a, int32_t la,
    const uint8_t*  seq_b, int32_t lb,
    const int8_t*   sub_matrix,   /* 20x20 row-major */
    int32_t         gap_open,
    int32_t         gap_extend,
    int32_t         band_width,   /* 0 or <=0 means full DP */
    int32_t*        score_ws,     /* two rows of lb+1 int32 */
    uint8_t*        tb_ws
) {
    int64_t cols = (int64_t)lb + 1;
    /* Initialize row 0 and column 0. We use NW-style scoring (global);
     * for orthologs this is appropriate because we expect them to be
     * alignable end-to-end. */
    int32_t* prev = score_ws;
    int32_t* H = score_ws + cols;
    uint8_t* TB = tb_ws;

    prev[0] = 0;
    TB[0] = TB_STOP;
    for (int32_t j = 1; j <= lb; j++) {
        prev[j] = gap_open + (j - 1) * gap_extend;
        TB[j] = TB_LEFT;
    }
    /* Only traceback directions survive beyond the two active rows. */
    for (int32_t i = 1; i <= la; i++) {
        int64_t row = i * cols;
        int64_t prev_row = row - cols;
        H[0] = gap_open + (i - 1) * gap_extend;
        TB[row] = TB_UP;

        int32_t j_lo = 1, j_hi = lb;
        if (band_width > 0) {
            /* Proportional diagonal band */
            int32_t j_center = (int32_t)(((int64_t)i * lb) / la);
            j_lo = j_center - band_width;
            j_hi = j_center + band_width;
            if (j_lo < 1) j_lo = 1;
            if (j_hi > lb) j_hi = lb;
            /* Zero out out-of-band cells in this row so traceback doesn't
             * wander off. NEG_INF prevents them from being chosen. */
            for (int32_t j = 1; j < j_lo; j++) { H[j] = NEG_INF; TB[row + j] = TB_STOP; }
            for (int32_t j = j_hi + 1; j <= lb; j++) { H[j] = NEG_INF; TB[row + j] = TB_STOP; }
        }

        uint8_t a_aa = seq_a[i - 1];
        const int8_t* sub_row = (a_aa < 20) ? (sub_matrix + a_aa * 20) : NULL;

        for (int32_t j = j_lo; j <= j_hi; j++) {
            uint8_t b_aa = seq_b[j - 1];
            int32_t match_score;
            if (sub_row && b_aa < 20) {
                match_score = (int32_t)sub_row[b_aa];
            } else {
                match_score = 0;  /* unknown AA: neutral */
            }

            int32_t diag = prev[j - 1] + match_score;

            /* Affine gap. Simplified: any gap continuation uses gap_extend,
             * a gap opening uses gap_open. We track gap state implicitly via
             * TB (less exact than Gotoh but sufficient for orthologs).       */
            int32_t up_prev = prev[j];
            int32_t up_cost = (TB[prev_row + j] == TB_UP) ? gap_extend : gap_open;
            int32_t up = up_prev + up_cost;

            int32_t left_prev = H[j - 1];
            int32_t left_cost = (TB[row + j - 1] == TB_LEFT) ? gap_extend : gap_open;
            int32_t left = left_prev + left_cost;

            int32_t best = diag;
            uint8_t dir = TB_DIAG;
            if (up > best) { best = up; dir = TB_UP; }
            if (left > best) { best = left; dir = TB_LEFT; }

            H[j] = best;
            TB[row + j] = dir;
        }
        int32_t* swap = prev;
        prev = H;
        H = swap;
    }

    return prev[lb];
}

static int32_t pair_align_one(
    const uint8_t*  seq_a, int32_t la,
    const uint8_t*  seq_b, int32_t lb,
    const int8_t*   sub_matrix,   /* 20x20 row-major */
    int32_t         gap_open,
    int32_t         gap_extend,
    int32_t         band_width,   /* 0 or <=0 means full DP */
    int32_t*        score_ws,     /* two rows of lb+1 int32 */
    uint8_t*        tb_ws,        /* (la+1)*(lb+1) uint8 */
    uint8_t*        out_a,        /* caller buffer, at least la+lb long */
    uint8_t*        out_b,        /* same */
    int32_t         max_align_len,
    int32_t*        out_len
) {
    int64_t cols = (int64_t)lb + 1;

    int32_t score;
#if PA_DIAGONALS
    int diagonal = band_width <= 0 && la >= 64 && lb >= 64 && la < INT32_MAX-lb;
    if (diagonal)
        score = fill_diagonals(seq_a, la, seq_b, lb, sub_matrix, gap_open, gap_extend, score_ws, tb_ws);
    else
#endif
        score = fill_rows(seq_a, la, seq_b, lb, sub_matrix, gap_open, gap_extend, band_width, score_ws, tb_ws);

    /* Traceback from (la, lb) */
    int32_t i = la, j = lb;
    int32_t pos = 0;
    /* Write from the end: we'll reverse at the end. Use the caller's
     * buffer in reverse order. */
    while (i > 0 || j > 0) {
        if (pos >= max_align_len) {
            *out_len = 0;
            return -1;  /* overflow */
        }
        uint8_t dir;
        if (i == 0) dir = TB_LEFT;
        else if (j == 0) dir = TB_UP;
#if PA_DIAGONALS
        else if (diagonal) dir = tb_ws[diag_base(i+j, la, lb) + j];
#endif
        else dir = tb_ws[i * cols + j];

        if (dir == TB_DIAG) {
            out_a[pos] = seq_a[i - 1];
            out_b[pos] = seq_b[j - 1];
            i--; j--;
        } else if (dir == TB_UP) {
            out_a[pos] = seq_a[i - 1];
            out_b[pos] = 20;  /* gap */
            i--;
        } else if (dir == TB_LEFT) {
            out_a[pos] = 20;
            out_b[pos] = seq_b[j - 1];
            j--;
        } else {
            break;  /* STOP — shouldn't happen in NW */
        }
        pos++;
    }

    /* Reverse in place */
    for (int32_t k = 0; k < pos / 2; k++) {
        uint8_t ta = out_a[k]; out_a[k] = out_a[pos - 1 - k]; out_a[pos - 1 - k] = ta;
        uint8_t tb = out_b[k]; out_b[k] = out_b[pos - 1 - k]; out_b[pos - 1 - k] = tb;
    }

    *out_len = pos;
    return score;
}


void batch_pair_align_c(
    const uint8_t*  seqs_flat,        /* all sequences concatenated */
    const int64_t*  seq_offsets,
    const int32_t*  seq_lengths,
    const int8_t*   sub_matrix,        /* (20,20) row-major */
    int32_t         gap_open,
    int32_t         gap_extend,
    const int32_t*  pairs,              /* (M, 2): (a_idx, b_idx) */
    int32_t         M,
    int32_t         band_width,
    uint8_t*        out_align_a,        /* (M, max_align_len) */
    uint8_t*        out_align_b,        /* (M, max_align_len) */
    int32_t*        out_align_lens,     /* (M,) */
    int32_t         max_align_len,
    int32_t*        out_scores          /* (M,) int32 */
) {
    /* Find max (la+1)*(lb+1) across pairs for workspace sizing */
    int64_t max_cells = 0, max_cols = 0;
    for (int32_t p = 0; p < M; p++) {
        int32_t ai = pairs[p * 2];
        int32_t bi = pairs[p * 2 + 1];
        int64_t la = seq_lengths[ai];
        int64_t lb = seq_lengths[bi];
        int64_t cells = (la + 1) * (lb + 1);
        if (cells > max_cells) max_cells = cells;
        if (lb + 1 > max_cols) max_cols = lb + 1;
    }

    int32_t n_threads_actual = 1;
    #pragma omp parallel
    {
        #pragma omp single
        n_threads_actual = omp_get_num_threads();
    }

    /* Per-thread workspace */
    int32_t** score_wss = (int32_t**)calloc(n_threads_actual, sizeof(int32_t*));
    uint8_t** tb_wss    = (uint8_t**)calloc(n_threads_actual, sizeof(uint8_t*));
    for (int32_t t = 0; t < n_threads_actual; t++) {
        score_wss[t] = (int32_t*)malloc(2 * max_cols * sizeof(int32_t));
        tb_wss[t]    = (uint8_t*)malloc(max_cells * sizeof(uint8_t));
    }

    /* Dynamic teams must not grow beyond the workspace probe. */
    #pragma omp parallel num_threads(n_threads_actual)
    {
        int32_t tid = omp_get_thread_num();
        int32_t* score_ws = score_wss[tid];
        uint8_t* tb_ws    = tb_wss[tid];

        #pragma omp for schedule(dynamic, 32)
        for (int32_t p = 0; p < M; p++) {
            int32_t ai = pairs[p * 2];
            int32_t bi = pairs[p * 2 + 1];
            int64_t a_off = seq_offsets[ai];
            int64_t b_off = seq_offsets[bi];
            int32_t la = seq_lengths[ai];
            int32_t lb = seq_lengths[bi];

            uint8_t* out_a = out_align_a + (int64_t)p * max_align_len;
            uint8_t* out_b = out_align_b + (int64_t)p * max_align_len;
            int32_t align_len = 0;

            int32_t s = pair_align_one(
                seqs_flat + a_off, la,
                seqs_flat + b_off, lb,
                sub_matrix, gap_open, gap_extend,
                band_width, score_ws, tb_ws,
                out_a, out_b, max_align_len, &align_len
            );

            out_align_lens[p] = align_len;
            if (out_scores) out_scores[p] = s;
        }
    }

    for (int32_t t = 0; t < n_threads_actual; t++) {
        free(score_wss[t]);
        free(tb_wss[t]);
    }
    free(score_wss);
    free(tb_wss);
}
