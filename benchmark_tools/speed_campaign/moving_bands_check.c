/* Direct 64-lane band relocation stress test; compile with GCC -march=native
 * -O2 -fopenmp -I CSRC -fsanitize=address,undefined -fno-sanitize-recover=all. */
#include "hmm_viterbi.c"
#include <assert.h>
#include <stdio.h>

#if HMM_BATCH32
static unsigned state = 41707;
static unsigned draw(unsigned limit) {
    state = 1664525u * state + 1013904223u;
    return (state >> 8) % limit;
}
#endif

int main(void) {
#if HMM_BATCH32
    int checked = 0, saturated = 0;
    const int lengths[] = {79, 80, 81, 253, 319, 320, 321, 513, 529};
    const int bands[] = {1, 7, 64, 127, 128, 255, 257};
    const int spreads[] = {47, 48, 49, 159, 254, 255, 256, 257, 1023};
    int8_t insert[20];
    memset(insert, -1, sizeof(insert));
    for (int trial = 0; trial < 192; ++trial) {
        int count = 33 + trial % 32;
        int L = lengths[trial % 9], bw = bands[trial % 7];
        int shortest = trial % 3 ? draw(201) : 0;
        int longest = shortest + spreads[(trial / 7) % 9];
        if (trial >= 188) {
            shortest = 0;
            longest = INT16_MAX;
            L = trial % 2 ? 81 : 321;
            bw = 1;
        }
        if (bw > longest) bw = longest;
        int32_t tr[7] = {0,-12,-10,-1,-3,-1,-3};
        if (trial % 4 == 0) tr[1] = tr[2] = tr[3] = tr[5] = -63;
        if (trial % 4 == 1) tr[4] = tr[6] = 0;
        int8_t *emit = malloc(L*20);
        for (int i = 0; i < L*20; ++i)
            emit[i] = i%20 ? (int)draw(12)-8 : 127;

        const uint8_t *targets[64];
        int32_t lens[64], scores[64];
        int n = longest+1;
        int32_t *rows = malloc(6*n*sizeof(*rows));
        for (int l = 0; l < count; ++l) {
            int t = shortest + draw(longest-shortest+1);
            if (l == 0) t = shortest;
            if (l == count-1) t = longest;
            lens[l] = t;
            uint8_t *p = t ? malloc(t) : NULL;
            for (int j = 0; j < t; ++j)
                p[j] = l == 3 ? 0 : j%79 == 0 ? 255 : 1 + draw(21);
            targets[l] = p;
        }
        for (int l = count; l < 64; ++l) {
            targets[l] = targets[count-1];
            lens[l] = longest;
        }
        __m512i *h = aligned_alloc(64, n*64);
        __m512i *d = aligned_alloc(64, n*64);
        __m512i *packed = aligned_alloc(64, n*64);
        int ok = hmm_viterbi_batch64(emit, insert, tr, L, targets, lens, shortest,
                                    longest, bw, h, d, packed, count, scores);
        assert(ok);
        for (int l = 0; l < count; ++l) {
            int ref = hmm_viterbi_one(emit, insert, tr, L, targets[l], lens[l], bw, 0,
                rows, rows+n, rows+2*n, rows+3*n, rows+4*n, rows+5*n);
            assert(ref == scores[l]);
            ++checked;
            saturated += ref >= 255;
            free((void*)targets[l]);
        }
        free(h);
        free(d);
        free(packed);
        free(rows);
        free(emit);
    }
    assert(saturated > 0);
    printf("%d scores matched; %d required a wider retry\n", checked, saturated);
    return 0;
#else
    return 77;
#endif
}
