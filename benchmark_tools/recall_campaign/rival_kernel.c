/* R337: four distinct directed challengers per target proteome. */
#include "spaced.c"

enum { BEST_RIVALS=4, SHORT_CAP=512, SHORT_WORDS=59049 };

static inline int short_code(const uint8_t *p) {
    int u=0;
    for (int i=0;i<5;i++) {
        if (p[i]>=9) return -1;
        u=u*9+p[i];
    }
    return u;
}

static inline int local5(const uint8_t *q, const uint8_t *s, int a, int b,
                         int n, int k, const int8_t *m) {
    int v=0,best=0;
    for (int i=0;i<5;i++) v+=cost(q[a+i],s[b+i],m);
    for (int i=1,h=0;i<=a && i<=b;i++) {
        h+=cost(q[a-i],s[b-i],m);
        if (h>best) best=h;
        if (h<best-DROP) break;
    }
    v+=best;
    best=0;
    for (int i=5,h=0;i<n-a && i<k-b;i++) {
        h+=cost(q[a+i],s[b+i],m);
        if (h>best) best=h;
        if (h<best-DROP) break;
    }
    return v+best;
}

/* Input tids ordered by increasing checkpoint id. The caller bounds
 * counts, shapes and word offsets and keeps the sequence store alive. */
int challengers(int nq, const int32_t *qids, int ns, const int32_t *tids,
                const uint8_t *data, const uint8_t *reduced, const int64_t *off,
                const int32_t *len, const int8_t *m, int width, int workers, int32_t *out) {
    if (nq<0 || ns<0 || (width!=9 && width!=5) || workers<1) return 1;
    int cap=width==9 ? CAP : SHORT_CAP;
    int words=width==9 ? WORDS : SHORT_WORDS;
    int32_t *start=malloc((words+1)*sizeof(*start));
    uint16_t *count=calloc(words,sizeof(*count));
    if (!start || !count) { free(start); free(count); return 1; }
    for (int t=0;t<ns;t++) {
        int id=tids[t];
        const uint8_t *s=reduced+off[id];
        for (int j=0;j<=len[id]-width;j++) {
            int u=width==9 ? word(s+j) : short_code(s+j);
            if (u>=0 && count[u]<=cap) count[u]++;
        }
    }
    start[0]=0;
    for (int i=0;i<words;i++) {
        if (count[i]>cap) count[i]=0;
        start[i+1]=start[i]+count[i];
    }
    token *post=malloc((start[words]+1)*sizeof(*post));
    if (!post) { free(start); free(count); return 1; }
    for (int t=0;t<ns;t++) {
        int id=tids[t];
        const uint8_t *s=reduced+off[id];
        for (int j=0;j<=len[id]-width;j++) {
            int u=width==9 ? word(s+j) : short_code(s+j);
            if (u>=0 && count[u]) {
                int index=start[u+1]-count[u]--;
                post[index]=(token){id,j};
            }
        }
    }
    free(count);
    #pragma omp parallel for schedule(dynamic,8) num_threads(workers)
    for (int i=0;i<nq;i++) {
        int x=qids[i], n=len[x];
        int top[BEST_RIVALS]={0};
        int32_t *ids=out+(size_t)i*BEST_RIVALS;
        for (int a=0;a<BEST_RIVALS;a++) ids[a]=-1;
        for (int j=0;j<=n-width;j++) {
            const uint8_t *s=reduced+off[x]+j;
            int u=width==9 ? word(s) : short_code(s);
            if (u<0) continue;
            for (int w=start[u];w<start[u+1];w++) {
                int y=post[w].seq, b=post[w].pos, k=len[y], span;
                if (n>3*k || k>3*n) continue;
                int score=width==9 ? extend(data+off[x],data+off[y],j,b,n,k,m,&span)
                                   : local5(data+off[x],data+off[y],j,b,n,k,m);
                if (score<MINIMUM || score<top[BEST_RIVALS-1]) continue;
                int old=0;
                while (old<BEST_RIVALS && ids[old]!=y) old++;
                if (old<BEST_RIVALS && top[old]>=score) continue;
                int index=0;
                while (index<old && (top[index]>score ||
                        (top[index]==score && ids[index]<y))) index++;
                if (index==BEST_RIVALS) continue;
                for (int a=(old<BEST_RIVALS ? old : BEST_RIVALS-1);a>index;a--) {
                    top[a]=top[a-1]; ids[a]=ids[a-1];
                }
                top[index]=score;
                ids[index]=y;
            }
        }
    }
    free(start);
    free(post);
    return 0;
}
