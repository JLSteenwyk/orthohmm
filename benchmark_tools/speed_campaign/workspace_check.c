/* GCC/OpenMP diagnostic. Compile with -I CSRC -fopenmp -march=native
 * -Wl,--wrap=GOMP_parallel,--wrap=aligned_alloc. Report contract violations
 * and constrain the team/round allocations so even the old code runs safely.
 * Compile without -DPROBE to test the real runtime under ASan instead. */
#include "hmm_viterbi.c"
#include "pair_align.c"
#include <assert.h>
#include <stdio.h>

static int sizes, unbounded, regions;
#ifdef PROBE
void *__real_aligned_alloc(size_t, size_t);
void *__wrap_aligned_alloc(size_t alignment, size_t size) {
    size_t extra = size % alignment;
    if (extra) ++sizes;
    return __real_aligned_alloc(alignment, extra ? size + alignment - extra : size);
}

/* Simulate a one-thread workspace probe followed by a potentially larger
 * team. Intercept before executing a region with insufficient workspace. */
typedef void (*worker)(void *);
void __real_GOMP_parallel(worker, void *, unsigned, unsigned);
void __wrap_GOMP_parallel(worker fn, void *data, unsigned requested, unsigned flags) {
    if ((regions++ % 2) && requested != 1) ++unbounded;
    __real_GOMP_parallel(fn, data, 1, flags);
}
#endif

int main(void) {
    enum { MAX = 96, N = 129 };
    int8_t emit[MAX*20], insert[20], matrix[400];
    int64_t off[] = {0};
    int32_t len[1], pairs[2*N] = {0}, s[N], expected[N], out[N], overflows;
    int32_t tr[] = {0, -12, -12, -1, -1, -1, -1};
    uint8_t seq[MAX] = {0}, a[MAX*N*2], b[MAX*N*2];
    memset(matrix, 4, sizeof(matrix));
    memset(emit, 4, sizeof(emit));
    memset(insert, -1, sizeof(insert));
    omp_set_num_threads(4);
    for (int l = 61; l <= MAX; ++l) {
        len[0] = l;
#define INPUTS emit, insert, tr, off, len, seq, off, len, pairs, N, 16
        batch_hmm_viterbi_c(INPUTS, expected);
        batch_hmm_viterbi_xdrop_c(INPUTS, 0, s);
        assert(!memcmp(s, expected, sizeof(s)));
        batch_hmm_viterbi_avx2_c(INPUTS, 0, s);
        assert(!memcmp(s, expected, sizeof(s)));
        batch_hmm_viterbi_int16_c(INPUTS, 0, s, &overflows);
        assert(!overflows && !memcmp(s, expected, sizeof(s)));
#if HMM_HAVE_AVX2
        batch_hmm_viterbi_multipair_avx2_c(INPUTS, s);
        assert(!memcmp(s, expected, sizeof(s)));
#endif
#undef INPUTS
        batch_pair_align_c(seq, off, len, matrix, -12, -1, pairs, N, 16, a, b, out, MAX*2, s);
        for (int p = 0; p < N; ++p)
            assert(s[p] == 4*l && out[p] == l && expected[p] == 4*l);
    }
    printf("36 lengths, %d pairs per call; %d bad sizes, %d unbounded teams in %d regions\n",
           N, sizes, unbounded, regions);
#ifdef PROBE
    assert(regions == 36 * (HMM_HAVE_AVX2 ? 12 : 10));
#endif
    return sizes || unbounded;
}
