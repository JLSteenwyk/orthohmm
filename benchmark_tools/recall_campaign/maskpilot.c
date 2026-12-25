/* R052: sensitivity probe for restricted-alphabet HMM suggestions.
 * Reuse R025 scoring with the same posting cap and tie rule. */
#include <stdint.h>
#include <stdlib.h>
#include <math.h>

typedef struct { int32_t q,t,coherent,total; } row_t;

int rank_words(int32_t nq, const uint8_t *query, const int64_t *start, const int32_t *len,
               int32_t nt, const int32_t *tl, const int64_t *ptr, const int64_t *post,
               int32_t cap, int32_t threads, int32_t alpha, int32_t k, int32_t *out) {
    if (nq<0 || nt<1 || threads<1 || cap<1 ||
        !((alpha==20 && (k==4 || k==5)) || (alpha==9 && (k==6 || k==7)))) return 1;
    int mod=1;
    for (int i=1;i<k;i++) mod*=alpha;
    int failed=0;
    #pragma omp parallel num_threads(threads) reduction(|:failed)
    {
        row_t *r=calloc(nt,sizeof(*r));
        int32_t *seen=malloc(nt*sizeof(*seen));
        if (!r || !seen) failed=1;
        #pragma omp for schedule(dynamic,64)
        for (int i=0;i<nq;i++) {
            if (!r || !seen || len[i]<=k) continue;
            const uint8_t *s=query+start[i];
            int used=0,word=0,span=0;
            for (int j=0;j<len[i];j++) {
                if (s[j]>=alpha) {
                    span=word=0;
                    continue;
                }
                word=(word%mod)*alpha+s[j];
                if (++span<k) continue;
                const int64_t a=ptr[word],b=ptr[word+1];
                if (b-a>cap) continue;
                for (int64_t p=a;p<b;p++) {
                    int idx=(int)(post[p]>>32), pos=(int32_t)post[p];
                    row_t *v=&r[idx];
                    if (v->q==j) continue;
                    if (!v->total) seen[used++]=idx;
                    else v->coherent+=pos>v->t && abs((pos-v->t)-(j-v->q))<=8;
                    v->q=j;
                    v->t=pos;
                    v->total++;
                }
            }
            double max=0;
            for (int j=0;j<used;j++) {
                int id=seen[j];
                row_t v=r[id];
                r[id]=(row_t){0};
                if (!v.coherent) continue;
                double w=4.*v.coherent+v.total;
                double priority=w*w/(tl[id]+40.);
                if (priority>max || (priority==max && id<out[i])) {
                    out[i]=id;
                    max=priority;
                }
            }
        }
        free(seen);
        free(r);
    }
    return failed;
}
