/* GCC -O2 -march=native -I CSRC -fopenmp -fsanitize=address,undefined
 * -fno-sanitize-recover=all -fno-omit-frame-pointer -no-pie */
#include "pair_align.c"
#include <assert.h>
#include <stdio.h>

int main(void) {
#if PA_DIAGONALS && defined(__AVX512VBMI__)
    int32_t costs[][2] = {{-12,-3},{0,0},{-1,-127},{300,1},{-32000,-5},
                           {-32768,0},{32767,0},{0,-32769},{-200,-200}};
    int32_t sizes[] = {64,65,79,95,96,97,127,128,129,259,260};
    int cases = 0, retries = 0;
    long long cells = 0;
    for (int x = 0; x < 11; ++x) {
        for (int y = 0; y < 11; ++y) {
            int la = sizes[x], lb = sizes[y], n = (la+1)*(lb+1);
            uint8_t *a = malloc(la), *b = malloc(lb);
            int32_t *ws = malloc(2*(lb+1)*sizeof(*ws));
            uint8_t *expected = malloc(n), *got = malloc(n);
            int8_t matrix[400];
            for (int t = 0; t < 9; ++t) {
                for (int i = 0; i < la; ++i) a[i] = t == 2 && i%11 == 0 ? 255 : i%20;
                for (int j = 0; j < lb; ++j) b[j] = t == 2 && j%13 == 0 ? 20 : j%20;
                for (int k = 0; k < 400; ++k)
                    matrix[k] = t == 1 ? 0 : t == 5 ? 127 : ((k*29 + t*17)%256)-128;
                int g = costs[t][0], e = costs[t][1];
                int ref = fill_rows(a,la,b,lb,matrix,g,e,0,ws,expected);
                int32_t value;
                if (!fill_diagonal_words(a,la,b,lb,matrix,g,e,ws,got,&value)) {
                    ++retries;
                    value = fill_diagonals(a,la,b,lb,matrix,g,e,ws,got);
                }
                assert(value == ref);
                for (int i = 0; i <= la; ++i)
                    for (int j = 0; j <= lb; ++j)
                        assert(expected[i*(lb+1)+j] == got[diag_base(i+j,la,lb)+j]);
                cells += n;
                ++cases;
            }
            free(a);
            free(b);
            free(ws);
            free(expected);
            free(got);
        }
    }
    assert(retries > 0 && retries < cases);
    printf("%d alignments, %lld cells matched, %d wide fallbacks\n", cases, cells, retries);
    return 0;
#else
    return 77;
#endif
}
