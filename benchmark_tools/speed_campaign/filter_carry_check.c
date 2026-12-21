/* Compile like pack_columns_check.c with -I pointing at the candidate csrc. */
#include "kmer_prefilter.c"
#include <stdio.h>

int main(void) {
#if VECTOR_EXTENSION
    int cases = 0, retries = 0;
    for (int carry = 0; carry < 127; ++carry) {
        for (int first = -128; first < 128; ++first) {
            for (int second = -128; second < 128; ++second) {
                int8_t v[64] = {first, second}, got[64];
                /* Probe resets and propagation across all four sublanes. */
                v[15] = -10; v[16] = 11; v[31] = -4; v[32] = 7;
                v[47] = -128; v[48] = 7; v[63] = 1;
                __m512i result = scan_scores(_mm512_loadu_si512(v), _mm512_set1_epi8(carry));
                _mm512_storeu_si512(got, result);
                int score = carry;
                for (int i = 0; i < 64; ++i) {
                    score += v[i];
                    if (score < 0) score = 0;
                    if (got[i] != (score >= 127 ? 127 : score)) {
                        fprintf(stderr, "Mismatch %d %d %d at %d: %d vs %d\n",
                                carry, first, second, i, got[i], score);
                        return 1;
                    }
                    /* The full-width retry replaces everything after the first saturation. */
                    if (score >= 127) {
                        ++retries;
                        break;
                    }
                }
                ++cases;
            }
        }
    }
    printf("%d cases, %d saturation retries\n", cases, retries);
    return 0;
#else
    fputs("Requires the vector extension kernel\n", stderr);
    return 2;
#endif
}
