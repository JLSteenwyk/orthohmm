/* Use -march=native -fopenmp -O2 -fsanitize=address,undefined
 * -fno-sanitize-recover=all -I path/to/orthohmm/search/csrc. */
#ifndef VITERBI_SOURCE
#define VITERBI_SOURCE "hmm_viterbi.c"
#endif
#include VITERBI_SOURCE
#include <assert.h>
#include <stdio.h>

int main(void) {
#if HMM_BATCH32
    int checked = 0, saturated = 0;
    const int lengths[] = {0,1,15,16,17,31,32,33,63,64,65,127,128,129,258,259,320,32767};
    const int widths[] = {0,1,15,16,17,31,32,33,64,INT_MAX};
    const int penalties[] = {0,-1,-3,-1023,-1024,-2047,-32767};
    int8_t insert[20];
    memset(insert, -1, sizeof(insert));
    for (size_t a = 0; a < sizeof(lengths)/sizeof(*lengths); a++) {
        int T = lengths[a], n = T+1;
        uint8_t *target = T ? malloc(T) : NULL;
        int32_t *rows = malloc(6*n*sizeof(*rows));
        for (size_t b = 0; b < sizeof(widths)/sizeof(*widths); b++) {
            int width = widths[b], L = T == 32767 ? 51 : 303;
            int8_t *emit = malloc(20*L);
            for (size_t c = 0; c < sizeof(penalties)/sizeof(*penalties); c++) {
                int32_t tr[7] = {0,-12,-11,-1,penalties[c],-2,-3};
                if (c == 6) tr[1] = tr[2] = tr[3] = tr[5] = tr[6] = -32767;
                for (int trial = 0; trial < 3; trial++) {
                    for (int i = 0; i < 20*L; i++)
                        emit[i] = trial == 0 ? 127 : (int8_t)((i*73+trial*17)%256 - 128);
                    for (int j = 0; j < T; j++)
                        target[j] = trial == 0 ? 0 : j%31 == 0 ? 255 : (j*13+trial)%21;
                    const int expected = hmm_viterbi_one(emit, insert, tr, L, target, T,
                        width, 0, rows, rows+n, rows+2*n, rows+3*n, rows+4*n, rows+5*n);
                    memset(rows, 0x5a, 6*n*sizeof(*rows));
                    const int got = hmm_viterbi_columns(emit, insert, tr, L, target, T, width, rows);
                    assert(expected == got);
                    checked++;
                    saturated += expected >= INT16_MAX;
                }
            }
            free(emit);
        }
        free(rows);
        free(target);
    }
    assert(saturated > 0 && saturated < checked);
    printf("%d scalar matches including %d saturated scores\n", checked, saturated);
    return 0;
#else
    return 77;
#endif
}
