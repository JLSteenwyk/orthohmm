/* Compile with -I path/to/orthohmm/search/csrc, -march=native, -fopenmp,
 * -fsanitize=address,undefined -fno-sanitize-recover=all and -O2.
 * Use -DLEFT_ALIGNED for the original unshifted implementation. */
#include "hmm_viterbi.c"
#include <assert.h>
#include <stdio.h>

int main(void) {
#if HMM_BATCH32
    for (int test = 0; test < 544; ++test) {
        int32_t lens[32], shortest = INT32_MAX, longest = 0;
        const uint8_t *targets[32];
        for (int l = 0; l < 32; ++l) {
            lens[l] = test < 256 ? test : (test + l*17) % 256;
            if (test >= 512) {
                /* Rotate the longest unaligned allocation through every lane. */
                int distance = (l + 544 - test) % 32;
                lens[l] = distance < 16 ? INT16_MAX - distance : distance - 16;
            }
            if (lens[l] < shortest) shortest = lens[l];
            if (lens[l] > longest) longest = lens[l];
            uint8_t *src = lens[l] ? malloc(lens[l]) : NULL;
            for (int j = 0; j < lens[l]; ++j)
                src[j] = (j%7 == 0) ? (uint8_t)(test+l+j) : (l*9+j*3)%20;
            targets[l] = src;
        }
        __m256i *out = longest ? aligned_alloc(32, longest*sizeof(*out)) : NULL;
        uint16_t pad[32] = {0};
#ifdef LEFT_ALIGNED
        pack_target_columns(targets, lens, shortest, longest, out);
#else
        for (int l = 0; l < 32; ++l) pad[l] = (longest - lens[l])/2;
        pack_target_columns(targets, lens, shortest, longest, pad, out);
#endif
        for (int l = 0; l < 32; ++l) {
            for (int j = 0; j < lens[l]; ++j) {
                uint8_t aa = targets[l][j];
                assert(((uint8_t*)out)[32*(j+pad[l])+l] == (aa < 20 ? aa : 20));
            }
            free((void*)targets[l]);
        }
        free(out);
    }
    puts("544 batches matched");
    return 0;
#else
    return 77;
#endif
}
