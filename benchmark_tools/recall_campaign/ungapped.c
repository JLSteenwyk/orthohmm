/* Nominate close HMM candidates by extending a collinear pair of reduced words.
 * Only nomination uses this ungapped calculation. Accepted scores remain Viterbi. */
#include <stdint.h>
#include <stdlib.h>
#include <math.h>

enum { PRE=8, MAX_KEEP=3, XDROP=15 };
typedef struct {int pos,anchor; double value;} nominee;
typedef struct {int lastq,lastt,pos,anchor,coherent,total;} state;
typedef struct {int t,pos;} peak;

static int rank_better(double x,int a,double y,int b) {
    return x>y || (x==y && a<b);
}

static int extend(const uint8_t *q,int n,const uint8_t *t,int m,
                  int a,int b,const int8_t *matrix) {
    int total=0;
    for (int dir=-1; dir<=1;dir+=2) {
        int s=0,top=0;
        int i=dir>0?a:a-1,j=dir>0?b:b-1;
        while (i>=0 && j>=0 && i<n && j<m) {
            int u=q[i],v=t[j];
            s+=(u<20 && v<20)?matrix[20*u+v]:-3;
            if (s>top) top=s;
            if (s<top-XDROP) break;
            i+=dir;
            j+=dir;
        }
        total+=top;
    }
    return total;
}

int ungapped(int32_t nq,const uint8_t *query,const uint8_t *qr,const int64_t *qoff,const int32_t *ql,
             int32_t nt,const uint8_t *target,const int64_t *toff,const int32_t *tl,
             const int64_t *ptr,const int64_t *post,const int8_t *matrix,int32_t threads,
             int32_t *output) {
    if (nq<0 || nt<1 || threads<1) return 1;
    int failed=0;
    #pragma omp parallel num_threads(threads) reduction(|:failed)
    {
        state *r=calloc(nt,sizeof(*r));
        int32_t *seen=malloc(nt*sizeof(*seen));
        if (!r || !seen) failed=1;
        #pragma omp for schedule(dynamic,64)
        for (int i=0;i<nq;i++) {
            if (!r || !seen || ql[i]<=6) continue;
            const uint8_t *s=qr+qoff[i];
            int used=0,word=0,span=0;
            for (int j=0;j<ql[i];j++) {
                if (s[j]>=9) {
                    span=word=0;
                    continue;
                }
                word=(word%59049)*9+s[j];
                if (++span<6) continue;
                int64_t a=ptr[word],b=ptr[word+1];
                if (b-a>32) continue;
                for (int64_t p=a;p<b;p++) {
                    int idx=(int)(post[p]>>32),pos=(int32_t)post[p];
                    state *v=&r[idx];
                    if (v->lastq==j) continue;
                    if (!v->total) seen[used++]=idx;
                    else if (pos>v->lastt && abs((pos-v->lastt)-(j-v->lastq))<=8) {
                        if (!v->coherent) {
                            v->pos=v->lastt;
                            v->anchor=v->lastq-5;
                        }
                        v->coherent++;
                    }
                    v->lastq=j;
                    v->lastt=pos;
                    v->total++;
                }
            }
            nominee slots[PRE]={{0}};
            peak details[PRE]={{0}};
            for (int j=0;j<used;j++) {
                int id=seen[j];
                state v=r[id];
                r[id]=(state){0};
                if (!v.coherent) continue;
                double w=4.*v.coherent+v.total;
                double score=w*w/(tl[id]+40.);
                int u=PRE;
                while (u>0 && rank_better(score,id,slots[u-1].value,slots[u-1].pos)) {
                    if (u<PRE) {
                        slots[u]=slots[u-1];
                        details[u]=details[u-1];
                    }
                    u--;
                }
                if (u<PRE) {
                    slots[u]=(nominee){id,v.anchor,score};
                    details[u]=(peak){v.pos,v.coherent};
                }
            }
            int32_t *out=output+(int64_t)i*MAX_KEEP*4;
            for (int j=0;j<PRE && slots[j].value>0;j++) {
                int id=slots[j].pos;
                int val=extend(query+qoff[i],ql[i],target+toff[id],tl[id],
                              slots[j].anchor,details[j].t,matrix);
                int u=MAX_KEEP;
                while (u>0 && rank_better(val,j,out[(u-1)*4+2],out[(u-1)*4+1])) {
                    if (u<MAX_KEEP) {
                        for (int l=0;l<4;l++) out[4*u+l]=out[4*(u-1)+l];
                    }
                    u--;
                }
                if (u<MAX_KEEP) {
                    out[4*u]=id;
                    out[4*u+1]=j;
                    out[4*u+2]=val;
                    out[4*u+3]=details[j].pos;
                }
            }
        }
        free(seen);
        free(r);
    }
    return failed;
}
