/* Compile with -I CSRC -O2 -march=native -fopenmp and ASan/UBSan.
 * A fixed count tie makes shortlist membership independent of scoring. */
#include "kmer_prefilter.c"
#include <assert.h>
#include <stdio.h>

static uint32_t state = 374819;
static unsigned draw(unsigned limit) {
    state = state * 1664525u + 1013904223u;
    return (state >> 8) % limit;
}

static int scalar(const uint8_t* q, int nq, const uint8_t* t, int nt, const int8_t* m) {
    int best = 0;
    for (int d = 0; d < 3; ++d) {
        int shift = (nt - nq) * d / 2;
        int i = shift < 0 ? -shift : 0, j = i + shift;
        int score = 0;
        for (; i < nq && j < nt; ++i, ++j) {
            score += q[i] < 20 && t[j] < 20 ? m[q[i]*20+t[j]] : -4;
            if (score < 0) score = 0;
            if (score > best) best = score;
        }
    }
    return best;
}

int main(void) {
    enum { N=321 };
    const int cases[] = {63,64,65,78,79,80,95,127,128,129,191,255,256,257,512,1025,2049};
    const int sizes[] = {23,24,31,32,33,63,64,65,127,128,129,151,152,191,192,193,320,321};
    int8_t matrix[400], scores[SCORE_BYTES];
    int32_t lens[N], got[N+2], expected[N], rank[N];
    int64_t off[N], index[] = {0,N};
    uint16_t ids[N];
    int32_t freq[] = {N};
    int total = 0, overflows = 0, batched = 0;
    for (int it = 0; it < 612; ++it) {
        int len = cases[it%17], n = sizes[it%18];
        for (int i = 0; i < 400; ++i)
            matrix[i] = it%3 ? (int)draw(16)-8 : (int)draw(256)-128;
        if (it%7 == 0) memset(matrix, 0, sizeof(matrix));
        prepare_scores(scores, matrix);
        uint8_t *q = malloc(len), *seed = malloc(len);
        memset(seed, 20, len);
        seed[0] = 0;
        for (int i = 0; i < len; ++i) q[i] = i%61 ? draw(22) : 255;
        int bytes = 0;
        for (int j = 0; j < N; ++j) {
            ids[j] = j;
            off[j] = bytes;
            lens[j] = len + draw(131);
            if (it%4 == 1) lens[j] = 64 + draw(64);
            if (it%4 == 2) lens[j] = len > 128 ? (len/64-1)*64 + draw(64) : draw(128);
            if (it%4 == 3 && j%3 == 0) lens[j] = draw(len+1);
            bytes += lens[j];
        }
        uint8_t *db = malloc(bytes);
        for (int i = 0; i < bytes; ++i) db[i] = i%79 ? draw(22) : draw(256);
        for (int j = 0; j < n; ++j) {
            rank[j] = scalar(q,len,db+off[j],lens[j],matrix);
            overflows += rank[j] >= 255;
            int pos = j;
            while (pos && rank[expected[pos-1]] < rank[j]) {
                expected[pos] = expected[pos-1];
                --pos;
            }
            expected[pos] = j;
        }
#ifdef TARGET_LANES
        /* Check score values separately from ranks: clipping two scores
         * could accidentally preserve their ID order. Include singletons
         * to exercise every possible number of inactive lanes. */
        if (len >= LENGTH_BIN) {
            for (int bin = 0; bin < NUM_BINS; ++bin) {
                int32_t group[TARGET_LANES], values[TARGET_LANES], count = 0, span = 0;
                for (int j = 0; j <= n; ++j) {
                    if (j < n) {
                        if (lens[j] < LENGTH_BIN) continue;
                        int bucket = lens[j] >= len ? 0 : lens[j]/LENGTH_BIN;
                        if (bucket != bin) continue;
                        group[count++] = j;
                        if (lens[j] > span) span = lens[j];
                    }
                    if (count && (j == n || count == TARGET_LANES)) {
                        uint8_t* pad = bin ? malloc(count * (span + LENGTH_BIN)) : NULL;
                        score_target_batch(q, len, scores, db, off, lens, group, count, pad, values);
                        for (int k = 0; k < count; ++k)
                            assert(values[k] == rank[group[k]]);
                        batched += count;
                        free(pad);
                        count = span = 0;
                    }
                }
            }
        }
#endif
        for (int cap = n; cap; cap /= 7) {
            got[0] = got[cap+1] = -1;
            int count = score_query_full(seed,len,1,1,index,NULL,ids,freq,N,N,1,n,
                                         q,db,off,lens,scores,cap,got+1);
            assert(count == cap && got[0] == -1 && got[cap+1] == -1);
            for (int j = 0; j < cap; ++j)
                assert(got[j+1] == expected[j]);
        }
        total += n;
        free(db);
        free(q);
        free(seed);
    }
    printf("%d scalar rankings, %d scores >= 255, %d direct batched scores, 612 shortlists\n",
           total, overflows, batched);
    return 0;
}
