/*
 * C/OpenMP k-mer prefilter with ungapped extension re-ranking.
 *
 * Pipeline per query:
 *   Phase A: k-mer counting → identify candidate targets
 *   Phase A.5: Ungapped extension scoring → re-rank candidates by alignment potential
 *   Top-K selection by extension score → high-quality candidate set
 *
 * The key insight: k-mer count is a poor proxy for alignment quality.
 * Ungapped extension (Kadane's algorithm with substitution matrix) on
 * 3 diagonals gives a much better estimate for ~3x the cost of Phase A
 * alone, but produces dramatically better candidates for downstream
 * HMM Viterbi scoring.
 *
 * Build:
 *   gcc -O3 -march=native -fopenmp -shared -fPIC -o kmer_prefilter.so kmer_prefilter.c
 */

#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <omp.h>

#if defined(__AVX2__) || (defined(__AVX512VBMI__) && defined(__AVX512BW__))
#include <immintrin.h>
#endif

#if defined(__AVX512VBMI__) && defined(__AVX512BW__)
#define VECTOR_EXTENSION 1
#else
#define VECTOR_EXTENSION 0
#endif

enum {
    BYTE_TABLE = 256 * 256,
    /* The final vector lookup reads 128 bytes starting at row 18. */
    PACKED_TABLE = VECTOR_EXTENSION * (18 * 20 + 128),
    /* One trailing byte selects the vector lookup format. */
    SCORE_BYTES = BYTE_TABLE + PACKED_TABLE + VECTOR_EXTENSION
};

void prefilter_set_num_threads(int32_t n) {
    omp_set_num_threads(n);
}

/* Late search against an absent species: keep at most one coherent target.
 * Positions in each posting list are sorted by sequence and
 * offset. Count one match per query position (the earliest target offset). */
typedef struct {
    int32_t last_query, last_target, coherent, positions;
} seed_run;

static int32_t coherent_targets(
    int32_t nq, const uint8_t *query, const int64_t *offsets, const int32_t *lengths,
    int32_t nt, const int32_t *target_lengths, const int64_t *index_offsets,
    const int64_t *entries, int32_t cap, int32_t threads, int32_t *out, int reduced
) {
    if (nq < 0 || nt < 1 || cap < 1 || threads < 1) return 1;
    const int alphabet = reduced ? 9 : 20;
    const int word = reduced ? 6 : 5;
    int failed = 0;
    #pragma omp parallel num_threads(threads) reduction(|:failed)
    {
        seed_run *runs = calloc((size_t)nt, sizeof(*runs));
        int32_t *seen = malloc((size_t)nt * sizeof(*seen));
        if (!runs || !seen) failed = 1;
        #pragma omp for schedule(dynamic,64)
        for (int32_t i = 0; i < nq; i++) {
            out[i] = -1;
            if (!runs || !seen || lengths[i] <= word) continue;
            const uint8_t *s = query + offsets[i];
            int32_t used = 0, code = 0, span = 0;
            for (int32_t j = 0; j < lengths[i]; j++) {
                if (s[j] >= alphabet) {
                    span = code = 0;
                    continue;
                }
                code = reduced ? (code % 59049) * 9 + s[j] : (code % 160000) * 20 + s[j];
                if (++span < word) continue;
                int64_t begin = index_offsets[code], end = index_offsets[code + 1];
                if (end - begin > cap) continue;
                for (int64_t k = begin; k < end; k++) {
                    int32_t t = (int32_t)(entries[k] >> 32);
                    int32_t pos = (int32_t)entries[k];
                    seed_run *r = &runs[t];
                    if (r->last_query == j) continue;
                    if (!r->positions) seen[used++] = t;
                    else if (pos > r->last_target &&
                             abs((j - r->last_query) - (pos - r->last_target)) <= 8)
                        r->coherent++;
                    r->positions++;
                    r->last_query = j;
                    r->last_target = pos;
                }
            }
            double best = 0;
            for (int32_t j = 0; j < used; j++) {
                int32_t t = seen[j];
                seed_run *r = &runs[t];
                if (r->coherent) {
                    double support = 4. * r->coherent + r->positions;
                    double value = support * support / (target_lengths[t] + 40.);
                    if (value > best || (value == best && t < out[i])) {
                        out[i] = t;
                        best = value;
                    }
                }
                *r = (seed_run){0};
            }
        }
        free(runs);
        free(seen);
    }
    return failed;
}

int32_t coherent_targets_c(
    int32_t nq, const uint8_t *query, const int64_t *offsets, const int32_t *lengths,
    int32_t nt, const int32_t *target_lengths, const int64_t *index_offsets,
    const int64_t *entries, int32_t cap, int32_t threads, int32_t *out
) {
    return coherent_targets(nq, query, offsets, lengths, nt, target_lengths,
                            index_offsets, entries, cap, threads, out, 0);
}

int32_t coherent_reduced_targets_c(
    int32_t nq, const uint8_t *query, const int64_t *offsets, const int32_t *lengths,
    int32_t nt, const int32_t *target_lengths, const int64_t *index_offsets,
    const int64_t *entries, int32_t cap, int32_t threads, int32_t *out
) {
    return coherent_targets(nq, query, offsets, lengths, nt, target_lengths,
                            index_offsets, entries, cap, threads, out, 1);
}

static int cmp_score_desc(const void* a, const void* b) {
    int64_t va = *(const int64_t*)a;
    int64_t vb = *(const int64_t*)b;
    return (vb > va) - (vb < va);
}

/* ─── Phase A: k-mer counting with prefetch ─────────────────────── */

static void phase_a_score(
    const uint8_t*  q_seq,
    int32_t         q_len,
    int32_t         k,
    int32_t         alpha_size,
    const int64_t*  kmer_offsets,
    const int64_t*  kmer_entries,
    const uint16_t* target_ids,
    const int32_t*  kmer_freqs,
    int32_t         freq_thresh,
    int32_t         num_db,
    int16_t*        target_counts
) {
    int32_t num_kmers = q_len - k + 1;
    if (num_kmers <= 0) return;

    for (int32_t qpos = 0; qpos < num_kmers; qpos++) {
        int64_t kmer_val = 0;
        int valid = 1;
        for (int32_t j = 0; j < k; j++) {
            uint8_t r = q_seq[qpos + j];
            if (r >= (uint8_t)alpha_size) { valid = 0; break; }
            kmer_val = kmer_val * alpha_size + r;
        }
        if (!valid) continue;
        if (kmer_freqs[kmer_val] > freq_thresh) continue;

        int64_t s = kmer_offsets[kmer_val];
        int64_t e = kmer_offsets[kmer_val + 1];

        /* Prefetch next posting list */
        if (qpos + 1 < num_kmers) {
            int64_t nk = 0; int nv = 1;
            for (int32_t j = 0; j < k; j++) {
                uint8_t r = q_seq[qpos + 1 + j];
                if (r >= (uint8_t)alpha_size) { nv = 0; break; }
                nk = nk * alpha_size + r;
            }
            if (nv && kmer_freqs[nk] <= freq_thresh) {
                int64_t offset = kmer_offsets[nk];
                if (target_ids) __builtin_prefetch(target_ids + offset, 0, 1);
                else __builtin_prefetch(kmer_entries + offset, 0, 1);
            }
        }

        for (int64_t h = s; h < e; h++) {
            int32_t tid = target_ids ? target_ids[h] : (int32_t)(kmer_entries[h] >> 32);
            if (target_counts[tid] < 32767)
                target_counts[tid]++;
        }
    }
}


/* ─── Ungapped extension (Kadane's algorithm) ───────────────────── */

#if VECTOR_EXTENSION
/* BLOSUM62 fits in four bits after biasing by 4. Split its 210 unique
 * entries across low and high nibbles of a two-register lookup table. */
static int pack_symmetric(uint8_t* packed, const int8_t* matrix) {
    memset(packed, 0, 128);
    int index = 0;
    for (int i = 0; i < 20; i++) {
        for (int j = 0; j <= i; j++, index++) {
            int value = matrix[20*i+j] + 4;
            if ((unsigned)value > 15 || matrix[20*i+j] != matrix[20*j+i])
                return 0;
            packed[index & 127] |= value << (index >= 128 ? 4 : 0);
        }
    }
    return 1;
}
#endif

/* Cover every byte so noncanonical residues always score -4, without
 * branching inside the extension loop. Shared read-only across all workers. */
static void prepare_scores(int8_t* scores, const int8_t* matrix) {
    memset(scores, -4, 256 * 256);
    for (int i = 0; i < 20; i++)
        memcpy(scores + 256 * i, matrix + 20 * i, 20);
#if VECTOR_EXTENSION
    int8_t* packed = scores + BYTE_TABLE;
    packed[PACKED_TABLE] = pack_symmetric((uint8_t*)packed, matrix);
    if (!packed[PACKED_TABLE]) {
        memcpy(packed, matrix, 400);
        memset(packed + 400, 0, PACKED_TABLE - 400);
    }
#endif
}

static inline int32_t extend_step(int32_t score, int8_t value) {
    score += value;
    return score > 0 ? score : 0;
}

/* All three diagonals span the shorter sequence. Interleave independent
 * recurrences, preserving query-row/target-column order for asymmetric scores. */
static inline int32_t extend_interleaved(
    const uint8_t* shorter, const uint8_t* longer, int32_t length, int32_t delta,
    int a_stride, int b_stride, const int8_t* scores
) {
    int32_t start = 0, center = 0, end = 0;
    int32_t first = 0, middle = 0, last = 0;
    for (int32_t i = 0; i < length; i++) {
        const int8_t* row = scores + shorter[i] * a_stride;
        start = extend_step(start, row[longer[i] * b_stride]);
        center = extend_step(center, row[longer[i + delta / 2] * b_stride]);
        end = extend_step(end, row[longer[i + delta] * b_stride]);
        if (start > first) first = start;
        if (center > middle) middle = center;
        if (end > last) last = end;
    }
    int32_t best = first > middle ? first : middle;
    return last > best ? last : best;
}

#if VECTOR_EXTENSION

/* Parallel prefix scan of the ungapped local score. Each lane carries
 * the sum and best nonnegative suffix for a segment ending at that lane.
 * Negative saturation erases any incoming score below 127. Positive
 * saturation of a local score triggers a full-width retry. */
static inline __m512i scan_scores(__m512i value, __m512i incoming) {
    /* Only suffixes starting at byte zero can inherit the previous block.
     * Seed that byte before the scan; if it saturates, its local maximum
     * remains visible to the full-width retry. */
    value = _mm512_mask_adds_epi8(value, 1, value, incoming);
    /* A two-byte suffix is empty, the current byte, or the pair.
     * Reuse the pair sum as the first level of the prefix scan. */
    __m512i pair = _mm512_adds_epi8(value, _mm512_bslli_epi128(value, 1));
    __m512i best = _mm512_max_epi8(pair, value);
    best = _mm512_max_epi8(best, _mm512_setzero_si512());
    value = pair;
    /* Four independent 16-byte scans use lane-local shifts. The two
     * merge steps broadcast only the preceding segment's last byte. */
#define SCAN_SHIFT(n) do { \
    __m512i left = _mm512_bslli_epi128(best, n); \
    best = _mm512_max_epi8(best, _mm512_adds_epi8(value, left)); \
    value = _mm512_adds_epi8(value, _mm512_bslli_epi128(value, n)); \
} while (0)
    SCAN_SHIFT(2);
    SCAN_SHIFT(4);
    SCAN_SHIFT(8);
#undef SCAN_SHIFT
    __mmask64 odd = UINT64_C(0xffff0000ffff0000);
    __m512i idx = _mm512_mask_blend_epi8(UINT64_C(0xffffffff00000000),
                                 _mm512_set1_epi8(15), _mm512_set1_epi8(47));
    __m512i left = _mm512_maskz_permutexvar_epi8(odd, idx, best);
    best = _mm512_max_epi8(best, _mm512_adds_epi8(value, left));
    value = _mm512_adds_epi8(value, _mm512_maskz_permutexvar_epi8(odd, idx, value));
    __mmask64 high = UINT64_C(0xffffffff00000000);
    idx = _mm512_set1_epi8(31);
    left = _mm512_maskz_permutexvar_epi8(high, idx, best);
    return _mm512_max_epi8(best, _mm512_adds_epi8(value, left));
}

static inline __m512i extension_values(__m512i q, __m512i t, const int8_t* matrix) {
    /* Each two-register lookup fits six complete rows. Select the
     * corresponding group by query residue, masking unknowns last. */
    static const uint8_t row_offset[64] = {
        0,20,40,60,80,100, 0,20,40,60,80,100, 0,20,40,60,80,100, 0,20
    };
    __m512i base = _mm512_permutexvar_epi8(q, _mm512_loadu_si512(row_offset));
    __m512i idx = _mm512_add_epi8(base, t);
    __m512i v = _mm512_permutex2var_epi8(_mm512_loadu_si512(matrix), idx, _mm512_loadu_si512(matrix+64));
    for (int off = 6; off <= 18; off += 6) {
        __m512i next = _mm512_permutex2var_epi8(_mm512_loadu_si512(matrix+20*off), idx,
                                                 _mm512_loadu_si512(matrix+20*off+64));
        v = _mm512_mask_mov_epi8(v, _mm512_cmpge_epu8_mask(q, _mm512_set1_epi8(off)), next);
    }
    __mmask64 bad = _mm512_cmpge_epu8_mask(_mm512_max_epu8(q,t), _mm512_set1_epi8(20));
    return _mm512_mask_mov_epi8(v, bad, _mm512_set1_epi8(-4));
}

static inline __m512i symmetric_values(__m512i q, __m512i t, const int8_t* matrix) {
    /* Row i of the lower triangle starts at i*(i+1)/2. The high
     * index bit selects the nibble; the permute uses the low seven. */
    static const uint8_t offsets[64] = {
        0,1,3,6,10,15,21,28,36,45,55,66,78,91,105,120,136,153,171,190
    };
    __m512i hi = _mm512_max_epu8(q, t);
    __m512i base = _mm512_permutexvar_epi8(hi, _mm512_loadu_si512(offsets));
    __m512i idx = _mm512_add_epi8(base, _mm512_min_epu8(q, t));
    __m512i v = _mm512_permutex2var_epi8(_mm512_loadu_si512(matrix), idx,
                                         _mm512_loadu_si512(matrix+64));
    v = _mm512_mask_mov_epi8(v, _mm512_movepi8_mask(idx), _mm512_srli_epi16(v, 4));
    __mmask64 ok = _mm512_cmplt_epu8_mask(hi, _mm512_set1_epi8(20));
    __m512i biased = _mm512_maskz_mov_epi8(ok, _mm512_and_si512(v, _mm512_set1_epi8(15)));
    return _mm512_sub_epi8(biased, _mm512_set1_epi8(4));
}

/* Specialize once per sequence pair, not once per diagonal block. */
static inline __attribute__((always_inline)) int extend_mode(
    const uint8_t *q, int qlen, const uint8_t *t, int tlen, const int8_t *matrix, int packed
) {
    int length = qlen < tlen ? qlen : tlen;
    __m512i best = _mm512_setzero_si512();
    __m512i carry[3] = {best, best, best};
    int dq = qlen - length, dt = tlen - length;
    const int q_offset[] = {0, dq / 2, dq};
    const int t_offset[] = {0, dt / 2, dt};
    for (int64_t i = 0; i < length; i += 64) {
        __mmask64 active = length-i >= 64 ? UINT64_MAX : (UINT64_C(1) << (length-i))-1;
        #pragma GCC unroll 3
        for (int j = 0; j < 3; ++j) {
            __m512i a = _mm512_maskz_loadu_epi8(active, q+i+q_offset[j]);
            __m512i b = _mm512_maskz_loadu_epi8(active, t+i+t_offset[j]);
            __m512i values = packed ? symmetric_values(a, b, matrix) : extension_values(a, b, matrix);
            values = _mm512_maskz_mov_epi8(active, values);
            __m512i local = scan_scores(values, carry[j]);
            carry[j] = _mm512_permutexvar_epi8(_mm512_set1_epi8(63), local);
            best = _mm512_max_epi8(best, local);
        }
    }
    __m256i x = _mm256_max_epi8(_mm512_castsi512_si256(best), _mm512_extracti64x4_epi64(best,1));
    __m128i y = _mm_max_epi8(_mm256_castsi256_si128(x), _mm256_extracti128_si256(x,1));
    y = _mm_max_epi8(y, _mm_srli_si128(y,8));
    y = _mm_max_epi8(y, _mm_srli_si128(y,4));
    y = _mm_max_epi8(y, _mm_srli_si128(y,2));
    y = _mm_max_epi8(y, _mm_srli_si128(y,1));
    return _mm_extract_epi8(y,0);
}

static int extend_bytes(const uint8_t *q, int qlen, const uint8_t *t, int tlen,
                        const int8_t *matrix) {
    if (matrix[PACKED_TABLE])
        return extend_mode(q, qlen, t, tlen, matrix, 1);
    return extend_mode(q, qlen, t, tlen, matrix, 0);
}
#endif

static int32_t ungapped_extend_3diag(
    const uint8_t* q_seq, int32_t q_len,
    const uint8_t* t_seq, int32_t t_len,
    const int8_t* scores
) {
#if VECTOR_EXTENSION
    if (q_len >= 64 && t_len >= 64) {
        int score = extend_bytes(q_seq, q_len, t_seq, t_len, scores + BYTE_TABLE);
        if (score < 127) return score;
    }
#endif
    if (q_len <= t_len)
        return extend_interleaved(q_seq, t_seq, q_len, t_len - q_len, 256, 1, scores);
    return extend_interleaved(t_seq, q_seq, t_len, q_len - t_len, 1, 256, scores);
}


/* ─── Full pipeline: Phase A → extension re-rank → top-K ────────── */

#if VECTOR_EXTENSION
#define TARGET_LANES 64
#define SCORE_RESTART _mm512_set1_epi8(INT8_MIN)
typedef __m512i ScoreVector;
#define UNPACK(half, bits, x, y) _mm512_unpack##half##_epi##bits(x, y)
#elif defined(__AVX2__)
#define TARGET_LANES 32
#define SCORE_RESTART _mm256_set1_epi8(INT8_MIN)
typedef __m256i ScoreVector;
#define UNPACK(half, bits, x, y) _mm256_unpack##half##_epi##bits(x, y)
#endif

#ifdef TARGET_LANES
/* Transpose one 16-by-16 tile per 128-bit sublane. Each output vector
 * holds one residue from each target, in the original target order.
 * For a partial final tile, reload the last 16 valid residues and skip
 * columns that have already contributed to the running scores. */
static inline __attribute__((always_inline)) void score_tile(
    const uint8_t* const targets[TARGET_LANES], int k, const uint8_t* q,
    const int8_t* scores, ScoreVector* carry, ScoreVector* best, int skip
) {
    ScoreVector a[16];
    #pragma GCC unroll 16
    for (int i = 0; i < 16; ++i) {
#if VECTOR_EXTENSION
        a[i] = _mm512_castsi128_si512(_mm_loadu_si128((const __m128i*)(targets[i]+k)));
        a[i] = _mm512_inserti32x4(a[i], _mm_loadu_si128((const __m128i*)(targets[i+16]+k)), 1);
        a[i] = _mm512_inserti32x4(a[i], _mm_loadu_si128((const __m128i*)(targets[i+32]+k)), 2);
        a[i] = _mm512_inserti32x4(a[i], _mm_loadu_si128((const __m128i*)(targets[i+48]+k)), 3);
#else
        a[i] = _mm256_castsi128_si256(_mm_loadu_si128((const __m128i*)(targets[i]+k)));
        a[i] = _mm256_inserti128_si256(a[i], _mm_loadu_si128((const __m128i*)(targets[i+16]+k)), 1);
#endif
    }
#define TRANSPOSE(step, bits) do { \
    _Pragma("GCC unroll 16") \
    for (int i = 0; i < 16; ++i) { \
        if (i & step) continue; \
        ScoreVector x = a[i], y = a[i+step]; \
        a[i] = UNPACK(lo, bits, x, y); \
        a[i+step] = UNPACK(hi, bits, x, y); \
    } \
} while (0)
    TRANSPOSE(1, 8);
    TRANSPOSE(2, 16);
    TRANSPOSE(4, 32);
    TRANSPOSE(8, 64);
#undef TRANSPOSE
#undef UNPACK
    /* The four unpack stages reverse the low four column bits. */
    static const uint8_t column[16] = {0,8,4,12,2,10,6,14,1,9,5,13,3,11,7,15};
    #pragma GCC unroll 16
    for (int j = 0; j < 16; ++j) {
        if (j < skip) continue;
#if VECTOR_EXTENSION
        __m512i letters = _mm512_min_epu8(a[column[j]], _mm512_set1_epi8(20));
        __m512i row = _mm512_loadu_si512(scores + 256*q[k+j]);
        __m512i values = _mm512_permutexvar_epi8(letters, row);
        *carry = _mm512_adds_epi8(*carry, values);
        *best = _mm512_max_epi8(*best, *carry);
#else
        /* Each 128-bit shuffle uses the low four index bits. Move bit
         * four into the blend sign bit to select the other table half.
         * Index 20 holds the unknown-residue penalty. */
        __m256i letters = _mm256_min_epu8(a[column[j]], _mm256_set1_epi8(20));
        const __m128i* row = (const __m128i*)(scores + 256*q[k+j]);
        __m256i low = _mm256_broadcastsi128_si256(_mm_loadu_si128(row));
        __m256i high = _mm256_broadcastsi128_si256(_mm_loadu_si128(row+1));
        __m256i values = _mm256_blendv_epi8(_mm256_shuffle_epi8(low, letters),
                                            _mm256_shuffle_epi8(high, letters),
                                            _mm256_slli_epi16(letters, 3));
        *carry = _mm256_adds_epi8(*carry, values);
        *best = _mm256_max_epi8(*best, *carry);
#endif
    }
}

enum { LENGTH_BIN = 64, NUM_BINS = 32, MIN_BATCH = 3*TARGET_LANES/8 };

static inline int diagonal_start(int delta, int diagonal) {
    return diagonal == 0 ? 0 : diagonal == 1 ? delta/2 : delta;
}

/* Targets spanning the query need no copies. For shorter targets in
 * one length bin, align each diagonal in the longest target's query
 * window. Padding outside the true interval scores -4: it cannot start
 * a positive path or improve its maximum. */
static void score_target_batch(
    const uint8_t* q, int qlen, const int8_t* scores, const uint8_t* flat,
    const int64_t* offsets, const int32_t* lengths, const int32_t ids[TARGET_LANES],
    int count, uint8_t* padded, int32_t result[TARGET_LANES]
) {
    int span = qlen, stride = 0;
    if (padded) {
        span = 0;
        for (int l = 0; l < count; ++l)
            if (lengths[ids[l]] > span) span = lengths[ids[l]];
        stride = span + LENGTH_BIN;
        for (int l = 0; l < count; ++l) {
            int tid = ids[l], n = lengths[tid], pad = span - n;
            uint8_t* row = padded + l*stride;
            memset(row, 20, pad);
            memcpy(row + pad, flat + offsets[tid], n);
            memset(row + span, 20, pad);
        }
    }

    /* Bias by -128: lower saturation restarts at zero, upper
     * saturation triggers an exact retry for that target only. */
    ScoreVector best = SCORE_RESTART;
    for (int d = 0; d < 3; ++d) {
        const uint8_t* targets[TARGET_LANES];
        int start = diagonal_start(qlen - span, d);
        for (int l = 0; l < count; ++l) {
            int tid = ids[l];
            if (padded) {
                int pad = span - lengths[tid];
                /* Subtract the two rounded offsets, not half the
                 * length difference: odd centers may differ by one. */
                int before = diagonal_start(qlen - lengths[tid], d) - start;
                targets[l] = padded + l*stride + (pad - before);
            } else {
                targets[l] = flat + offsets[tid] + diagonal_start(lengths[tid] - qlen, d);
            }
        }
        for (int l = count; l < TARGET_LANES; ++l) targets[l] = targets[0];
        ScoreVector carry = SCORE_RESTART;
        int k = 0;
        for (; k <= span-16; k += 16)
            score_tile(targets, k, q + start, scores, &carry, &best, 0);
        if (k < span)
            score_tile(targets, span-16, q + start, scores, &carry, &best, k-(span-16));
    }
    int8_t values[TARGET_LANES];
#if VECTOR_EXTENSION
    _mm512_storeu_si512(values, best);
#else
    _mm256_storeu_si256((__m256i*)values, best);
#endif
    for (int l = 0; l < count; ++l) {
        int tid = ids[l];
        result[l] = values[l] < INT8_MAX ? values[l] - INT8_MIN :
            ungapped_extend_3diag(q, qlen, flat + offsets[tid], lengths[tid], scores);
    }
}
#endif

/* A min-heap keeps the weakest retained (score, inverted ID) at the root. */
static inline void sift_down(int64_t* heap, int32_t size, int32_t pos, int64_t key) {
    while (pos < size / 2) {
        int32_t child = pos * 2 + 1;
        if (child + 1 < size && heap[child + 1] < heap[child]) child++;
        if (key <= heap[child]) break;
        heap[pos] = heap[child];
        pos = child;
    }
    heap[pos] = key;
}

/* Batches can finish out of ID order. The inverted ID in the key
 * ensures the same survivors and ties as a score-descending full sort. */
static inline int32_t keep_score(int64_t* heap, int32_t nc, int32_t topk,
                                 int32_t used, int32_t tid, int32_t score) {
    int64_t key = ((int64_t)(uint32_t)score << 32) | (uint32_t)(INT32_MAX - tid);
    if (used < nc) {
        heap[used++] = key;
        if (used == nc && topk > nc) {
            for (int32_t j = nc / 2; j > 0; j--)
                sift_down(heap, nc, j - 1, heap[j - 1]);
        }
    } else if (key > heap[0]) {
        sift_down(heap, nc, 0, key);
    }
    return used;
}

static int32_t score_query_full(
    /* Remapped query (for k-mer lookup) */
    const uint8_t*  q_seq_remapped,
    int32_t         q_len,
    int32_t         k,
    int32_t         alpha_size,
    const int64_t*  kmer_offsets,
    const int64_t*  kmer_entries,
    const uint16_t* target_ids,
    const int32_t*  kmer_freqs,
    int32_t         freq_thresh,
    int32_t         num_db,
    int32_t         min_total_hits,
    int32_t         phase_a_topk,
    /* Original sequences (for extension scoring) */
    const uint8_t*  q_seq_original,
    const uint8_t*  t_flat_original,
    const int64_t*  t_offsets,
    const int32_t*  t_lengths,
    const int8_t*   sub_matrix,
    /* Output */
    int32_t         max_cands,
    int32_t*        out_ids
) {
    int32_t num_kmers = q_len - k + 1;
    if (num_kmers <= 0) return 0;

    /* Phase A: k-mer counting */
    int16_t* counts = (int16_t*)calloc(num_db, sizeof(int16_t));
    if (!counts) return -1;

    phase_a_score(q_seq_remapped, q_len, k, alpha_size,
                  kmer_offsets, kmer_entries, target_ids, kmer_freqs,
                  freq_thresh, num_db, counts);

    /* Collect Phase A survivors */
    int32_t num_passing = 0;
    for (int32_t i = 0; i < num_db; i++)
        if (counts[i] >= min_total_hits) num_passing++;

    if (num_passing == 0 || phase_a_topk <= 0) { free(counts); return 0; }

    /* Counts saturate at INT16_MAX. Find the cutoff without sorting all
     * targets; visit tied IDs in ascending order to preserve the top-K. */
    int32_t topk = phase_a_topk < num_passing ? phase_a_topk : num_passing;
    int32_t cutoff = min_total_hits, ties = topk;
    if (topk < num_passing) {
        int32_t highest = 0;
        for (int32_t i = 0; i < num_db; i++)
            if (counts[i] > highest) highest = counts[i];
        int32_t *hist = (int32_t*)calloc(highest + 1, sizeof(int32_t));
        if (!hist) { free(counts); return -1; }
        for (int32_t i = 0; i < num_db; i++) hist[counts[i]]++;
        cutoff = highest;
        while (hist[cutoff] < ties) ties -= hist[cutoff--];
        free(hist);
    }

    int32_t nc = topk < max_cands ? topk : max_cands;
    if (nc <= 0) { free(counts); return 0; }
    int64_t* ext_packed = (int64_t*)malloc(nc * sizeof(int64_t));
    if (!ext_packed) { free(counts); return -1; }
    int32_t used = 0;
#ifdef TARGET_LANES
    /* Bin zero spans the query. Shorter targets use bins 1..31.
     * At most 132 KiB per worker, shared between bins. On allocation
     * failure the original per-target scorer handles shorter targets. */
    int32_t ids[NUM_BINS][TARGET_LANES], values[TARGET_LANES];
    int pending[NUM_BINS] = {0};
    int max_span = q_len < NUM_BINS*LENGTH_BIN ? q_len : NUM_BINS*LENGTH_BIN;
    uint8_t* scratch = q_len > LENGTH_BIN && topk >= MIN_BATCH
        ? malloc(TARGET_LANES * (max_span + LENGTH_BIN)) : NULL;
#endif
    for (int32_t tid = 0; tid < num_db; tid++) {
        if (counts[tid] < cutoff) continue;
        if (counts[tid] == cutoff) {
            if (!ties) continue;
            ties--;
        }
#ifdef TARGET_LANES
        int bin = t_lengths[tid] >= q_len ? 0 : t_lengths[tid] / LENGTH_BIN;
        if (q_len >= LENGTH_BIN && topk >= MIN_BATCH &&
            (t_lengths[tid] >= q_len || (scratch && bin > 0 && bin < NUM_BINS))) {
            ids[bin][pending[bin]++] = tid;
            if (pending[bin] == TARGET_LANES) {
                score_target_batch(q_seq_original, q_len, sub_matrix, t_flat_original,
                                   t_offsets, t_lengths, ids[bin], TARGET_LANES,
                                   bin ? scratch : NULL, values);
                for (int j = 0; j < TARGET_LANES; ++j)
                    used = keep_score(ext_packed, nc, topk, used, ids[bin][j], values[j]);
                pending[bin] = 0;
            }
            continue;
        }
#endif
        int32_t score = ungapped_extend_3diag(
            q_seq_original, q_len, t_flat_original + t_offsets[tid], t_lengths[tid], sub_matrix);
        used = keep_score(ext_packed, nc, topk, used, tid, score);
    }
#ifdef TARGET_LANES
    for (int bin = 0; bin < NUM_BINS; ++bin) {
        int n = pending[bin];
        if (n >= MIN_BATCH)
            score_target_batch(q_seq_original, q_len, sub_matrix, t_flat_original,
                               t_offsets, t_lengths, ids[bin], n, bin ? scratch : NULL, values);
        for (int j = 0; j < n; ++j) {
            int tid = ids[bin][j];
            int32_t score = n >= MIN_BATCH ? values[j] : ungapped_extend_3diag(
                q_seq_original, q_len, t_flat_original + t_offsets[tid], t_lengths[tid], sub_matrix);
            used = keep_score(ext_packed, nc, topk, used, tid, score);
        }
    }
    free(scratch);
#endif
    free(counts);
    qsort(ext_packed, nc, sizeof(int64_t), cmp_score_desc);
    for (int32_t i = 0; i < nc; i++)
        out_ids[i] = (int32_t)(0x7FFFFFFF - (ext_packed[i] & 0xFFFFFFFF));

    free(ext_packed);
    return nc;
}


/* ─── Batch entry point (OpenMP parallel over queries) ───────────── */

void batch_prefilter_indexed_c(
    /* Remapped queries (for k-mer lookup) */
    const uint8_t*  q_flat,
    const int64_t*  q_offsets,
    const int32_t*  q_lengths,
    int32_t         nq,
    int32_t         k,
    int32_t         alpha_size,
    const int64_t*  kmer_offsets,
    const int64_t*  kmer_entries,
    const int32_t*  kmer_freqs,
    int32_t         freq_thresh,
    int32_t         num_db,
    int32_t         min_total_hits,
    int32_t         min_diag_hits,     /* unused, kept for API compat */
    int32_t         diag_bin_width,    /* unused, kept for API compat */
    int32_t         max_cands,
    int32_t         phase_a_topk,
    int32_t*        out_targets,
    int32_t*        out_counts,
    /* NEW: original sequences + sub matrix for extension scoring */
    const uint8_t*  q_flat_original,   /* NULL = skip extension, use kmer count */
    const uint8_t*  t_flat_original,
    const int64_t*  t_offsets_original,
    const int32_t*  t_lengths_original,
    const int8_t*   sub_matrix,
    const uint16_t* target_ids  /* compact postings instead of packed positions */
) {
    int use_extension = (q_flat_original != NULL && sub_matrix != NULL);
    int8_t scores[SCORE_BYTES];
    if (use_extension) prepare_scores(scores, sub_matrix);

    #pragma omp parallel for schedule(dynamic, 1)
    for (int32_t qi = 0; qi < nq; qi++) {
        int32_t q_len = q_lengths[qi];
        int32_t* row = out_targets + (int64_t)qi * max_cands;

        if (use_extension) {
            const uint8_t* q_remap = q_flat + q_offsets[qi];
            const uint8_t* q_orig  = q_flat_original + q_offsets[qi];

            out_counts[qi] = score_query_full(
                q_remap, q_len, k, alpha_size,
                kmer_offsets, kmer_entries, target_ids, kmer_freqs,
                freq_thresh, num_db, min_total_hits, phase_a_topk,
                q_orig, t_flat_original, t_offsets_original,
                t_lengths_original, scores,
                max_cands, row
            );
        } else {
            /* Fallback: Phase A only, rank by kmer count */
            int32_t num_kmers = q_len - k + 1;
            if (num_kmers <= 0) { out_counts[qi] = 0; continue; }

            const uint8_t* q_seq = q_flat + q_offsets[qi];
            int16_t* counts = (int16_t*)calloc(num_db, sizeof(int16_t));
            if (!counts) { out_counts[qi] = -1; continue; }

            phase_a_score(q_seq, q_len, k, alpha_size,
                          kmer_offsets, kmer_entries, target_ids, kmer_freqs,
                          freq_thresh, num_db, counts);

            int32_t nc = 0;
            for (int32_t i = 0; i < num_db && nc < max_cands; i++)
                if (counts[i] >= min_total_hits)
                    row[nc++] = i;

            out_counts[qi] = nc;
            free(counts);
        }
    }
}

/* Retain the packed-position ABI for older Python clients. */
void batch_prefilter_c(
    const uint8_t* q_flat, const int64_t* q_offsets, const int32_t* q_lengths,
    int32_t nq, int32_t k, int32_t alpha_size, const int64_t* kmer_offsets,
    const int64_t* kmer_entries, const int32_t* kmer_freqs, int32_t freq_thresh,
    int32_t num_db, int32_t min_total_hits, int32_t min_diag_hits,
    int32_t diag_bin_width, int32_t max_cands, int32_t phase_a_topk,
    int32_t* out_targets, int32_t* out_counts, const uint8_t* q_original,
    const uint8_t* t_original, const int64_t* t_offsets, const int32_t* t_lengths,
    const int8_t* sub_matrix
) {
    batch_prefilter_indexed_c(q_flat, q_offsets, q_lengths, nq, k, alpha_size,
        kmer_offsets, kmer_entries, kmer_freqs, freq_thresh, num_db, min_total_hits,
        min_diag_hits, diag_bin_width, max_cands, phase_a_topk, out_targets,
        out_counts, q_original, t_original, t_offsets, t_lengths, sub_matrix, NULL);
}
