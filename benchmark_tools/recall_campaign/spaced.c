/* Development-only, spaced 6-of-9 proposals. No change to HMM scoring. */
#include <stdint.h>
#include <stdlib.h>

enum { WORDS=531441, CAP=32, MINIMUM=40, DROP=15 };
typedef struct { int32_t seq, pos; } token;

static inline int word(const uint8_t *p) {
    if (p[0]>=9 || p[1]>=9 || p[3]>=9 || p[5]>=9 || p[7]>=9 || p[8]>=9)
        return -1;
    return (((((p[0]*9+p[1])*9+p[3])*9+p[5])*9+p[7])*9+p[8]);
}

static inline int cost(int i,int j,const int8_t *m) {
    return i<20 && j<20 ? m[i*20+j] : -3;
}

static inline int extend(const uint8_t *q, const uint8_t *s, int a, int b,
                         int n, int k, const int8_t *m, int *span) {
    int v=0, best=0, length=0;
    for (int i=0;i<9;i++) v+=cost(q[a+i],s[b+i],m);
    for (int i=1,h=0;i<=a && i<=b;i++) {
        h+=cost(q[a-i],s[b-i],m);
        if (h>best) { best=h; length=i; }
        if (h<best-DROP) break;
    }
    v+=best;
    int count=9+length;
    best=length=0;
    for (int i=9,h=0;i<n-a && i<k-b;i++) {
        h+=cost(q[a+i],s[b+i],m);
        if (h>best) { best=h; length=i-8; }
        if (h<best-DROP) break;
    }
    *span=count+length;
    return v+best;
}

/* Layout, range and lengths checked by spaced_search.rank. */
int spaced(int nq, const uint8_t *q, const uint8_t *qr, const int64_t *qo,
           const int32_t *ql, int ns, const uint8_t *s, const uint8_t *sr,
           const int64_t *so, const int32_t *sl, const int8_t *m, int workers,
           int32_t *out) {
    if (nq<0 || ns<0 || workers<=0) return 1;
    int32_t *start=malloc((WORDS+1)*sizeof(*start));
    uint8_t *counts=calloc(WORDS,sizeof(*counts));
    if (!start || !counts) { free(start); free(counts); return 1; }
    for (int i=0;i<ns;i++) {
        for (int j=0;j<=sl[i]-9;j++) {
            int u=word(sr+so[i]+j);
            if (u>=0 && counts[u]<=CAP) counts[u]++;
        }
    }
    start[0]=0;
    for (int i=0;i<WORDS;i++) {
        if (counts[i]>CAP) counts[i]=0;
        start[i+1]=start[i]+counts[i];
    }
    token *items=malloc((start[WORDS]+1)*sizeof(*items));
    if (!items) { free(start); free(counts); return 1; }
    for (int i=0;i<ns;i++) {
        for (int j=0;j<=sl[i]-9;j++) {
            int u=word(sr+so[i]+j);
            if (u>=0 && counts[u]) {
                int a=start[u+1]-counts[u]--;
                items[a]=(token){i,j};
            }
        }
    }
    free(counts);
    #pragma omp parallel for schedule(dynamic,64) num_threads(workers)
    for (int i=0;i<nq;i++) {
        int id=-1, top=MINIMUM-1, width=0;
        for (int j=0;j<=ql[i]-9;j++) {
            int u=word(qr+qo[i]+j);
            if (u<0) continue;
            for (int k=start[u];k<start[u+1];k++) {
                int z=items[k].seq;
                if (ql[i]>2*sl[z] || sl[z]>2*ql[i]) continue;
                int span;
                int val=extend(q+qo[i],s+so[z],j,items[k].pos,ql[i],sl[z],m,&span);
                if (val>top || (val==top && (z<id || (z==id && span>width)))) {
                    top=val;
                    id=z;
                    width=span;
                }
            }
        }
        out[3*i]=id;
        out[3*i+1]=id<0 ? 0 : top;
        out[3*i+2]=width;
    }
    free(items);
    free(start);
    return 0;
}
