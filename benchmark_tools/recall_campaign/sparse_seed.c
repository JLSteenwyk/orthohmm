/* Sparse representative seed screen, one target per query. Protein alphabet. */
#include <stdint.h>
#include <stdlib.h>
#include <math.h>

typedef struct {
    int32_t lastq, lastt, coherent, positions;
} seed_t;

int best_seed(int32_t nq, const uint8_t *query, const int64_t *start, const int32_t *len,
              int32_t nt, const int32_t *target_len, const int64_t *ptr,
              const int64_t *post, int32_t cap, int32_t threads, int32_t *out) {
    if (nq<0 || nt<1 || threads<=0 || cap<=0) return 1;
    int failed=0;
    #pragma omp parallel num_threads(threads) reduction(|:failed)
    {
        seed_t *scratch=calloc((size_t)nt,sizeof(seed_t));
        int32_t *seen=malloc((size_t)nt*sizeof(int32_t));
        if (!scratch || !seen) failed=1;
        #pragma omp for schedule(dynamic,64)
        for (int32_t i=0;i<nq;i++) {
            if (!seen || !scratch || len[i]<6) continue;
            const uint8_t *s=query+start[i];
            int32_t used=0, code=0, span=0;
            for (int32_t j=0;j<len[i];j++) {
                if (s[j]>=20) {
                    span=code=0;
                    continue;
                }
                code=(code%160000)*20+s[j];
                if (++span<5) continue;
                int64_t first=ptr[code], end=ptr[code+1];
                if (end-first>cap) continue;
                for (int64_t k=first;k<end;k++) {
                    int32_t t=(int32_t)(post[k]>>32);
                    int32_t pos=(int32_t)post[k];
                    seed_t *r=scratch+t;
                    if (r->lastq==j) continue;
                    if (!r->positions) seen[used++]=t;
                    else if (pos>r->lastt && abs((j-r->lastq)-(pos-r->lastt))<=8) r->coherent++;
                    r->positions++;
                    r->lastq=j;
                    r->lastt=pos;
                }
            }
            double best=0;
            int32_t *result=out+(int64_t)i*4;
            for (int32_t j=0;j<used;j++) {
                int32_t t=seen[j];
                seed_t *r=scratch+t;
                if (r->coherent>0) {
                    double count=4.*r->coherent+r->positions;
                    double val=count*count/((double)target_len[t]+40.);
                    if (val>best || (val==best && t<result[0])) {
                        result[0]=t;
                        result[1]=r->positions;
                        result[2]=r->coherent;
                        result[3]=used;
                        best=val;
                    }
                }
                *r=(seed_t){0};
            }
        }
        free(scratch);
        free(seen);
    }
    return failed ? 1:0;
}
