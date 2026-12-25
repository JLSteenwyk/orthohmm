/* Experimental secondary priority for the unmodified profile HMM scorer.
 * Fixed, label-blind criteria: 4 postings, adjacent consistent seeds
 * within 8 residues, and a square-root length adjustment. */
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

typedef struct {
    int32_t count, distinct, consistent, prev_q, prev_t;
} match_t;

int top_seeds(int32_t nq, const uint8_t *q, const int64_t *qo, const int32_t *ql,
              int32_t nt, const int32_t *tl, const int64_t *ptr, const int64_t *post,
              const int32_t *freq, int32_t high, int32_t topk, int32_t threads,
              int32_t *out) {
    if (nq < 0 || nt <= 0 || threads < 1 || topk < 1 || topk > 16) return -1;
    double *norm = malloc((size_t)nt * sizeof(*norm));
    if (!norm) return -1;
    for (int32_t t = 0; t < nt; t++) norm[t] = sqrt((double)tl[t]+40.);
    int failed = 0;
    #pragma omp parallel num_threads(threads) reduction(|:failed)
    {
        match_t *m = calloc((size_t)nt, sizeof(*m));
        if (!m) failed = 1;
        #pragma omp for schedule(dynamic, 64)
        for (int32_t i = 0; i < nq; i++) {
            if (!m) continue;
            memset(m, 0, (size_t)nt * sizeof(*m));
            const uint8_t *seq = q + qo[i];
            for (int32_t p = 0; p < ql[i]-3; p++) {
                if (seq[p]>=20 || seq[p+1]>=20 || seq[p+2]>=20 || seq[p+3]>=20) continue;
                int32_t key = ((seq[p]*20 + seq[p+1])*20 + seq[p+2])*20 + seq[p+3];
                if (freq[key] > high) continue;
                for (int64_t z = ptr[key]; z < ptr[key+1]; z++) {
                    int32_t t = (int32_t)(post[z] >> 32), u = (int32_t)post[z];
                    match_t *r = m+t;
                    if (r->count < INT32_MAX) r->count++;
                    if (r->prev_q == p+1) continue;
                    if (r->prev_q && u > r->prev_t &&
                        abs((p+1-r->prev_q) - (u-r->prev_t)) <= 8) r->consistent++;
                    r->prev_q = p+1;
                    r->prev_t = u;
                    r->distinct++;
                }
            }
            double scores[16] = {0};
            int32_t ids[16] = {0};
            int32_t used = 0;
            for (int32_t t = 0; t < nt; t++) {
                match_t *r = m + t;
                if (r->count < 4) continue;
                double score = (4.*r->consistent + r->distinct) / norm[t];
                if (used == topk && score <= scores[used-1]) continue;
                int32_t j = used < topk ? used++ : topk-1;
                while (j && score > scores[j-1]) {
                    scores[j] = scores[j-1];
                    ids[j] = ids[j-1];
                    j--;
                }
                scores[j] = score;
                ids[j] = t;
            }
            for (int j = 0; j < used; j++) {
                int32_t *rec = out + ((int64_t)i*topk + j)*4;
                rec[0] = ids[j];
                rec[1] = m[ids[j]].count;
                rec[2] = m[ids[j]].distinct;
                rec[3] = m[ids[j]].consistent;
            }
        }
        free(m);
    }
    free(norm);
    return failed ? -1 : 0;
}
