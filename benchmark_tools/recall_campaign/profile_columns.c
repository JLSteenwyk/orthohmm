/* R229. Single-core reference checked by test_profile_columns. Costs in 1/128 bits.
 * Nomination and band selection are fixed before seeing forward or reverse scores. */
#include <math.h>
#include <stdint.h>
#include <stdlib.h>

enum { CHANNELS=3, OPEN=13*64, EXTEND=3*64 };
typedef struct { int score, matches; } path;
typedef struct { path right[CHANNELS], down[CHANNELS]; } state;

static inline path better(path a,path b) {
    return a.score>b.score || (a.score==b.score && a.matches>=b.matches) ? a : b;
}

static inline path gap(path old,path prev) {
    old.score-=EXTEND;
    prev.score-=OPEN;
    return better(old,prev);
}

static inline int similarity(const float *a,const float *b) {
    float sum=0.f;
    for (int c=0;c<20;c++) sum+=a[c]*b[c];
    /* A small fixed shift penalizes unrelated emissions over long segments. */
    return (int)floorf(128.f*log2f(fmaxf(sum,1.e-15f))-12.8f+0.5f);
}

static void compare(const float *a,const float *b,const uint8_t *qa,const uint8_t *qb,
                    int n,int m,int center,int width,const int8_t *matrix,
                    int32_t *result,state *row) {
    const path zero={0,0};
    path peak[CHANNELS]={0};
    int first=0,after=0;
    for (int i=0;i<n;i++) {
        int lo=i+center-width,hi=i+center+width+1;
        if (lo<0) lo=0;
        if (hi>m) hi=m;
        if (lo>=hi) continue;
        path horizontal[CHANNELS]={0},left[CHANNELS]={0},diag[CHANNELS]={0};
        if (lo>first && lo<=after)
            for (int r=0;r<CHANNELS;r++) diag[r]=row[lo-1].right[r];
        for (int j=lo;j<hi;j++) {
            int costs[CHANNELS]={similarity(a+20*i,b+20*j),
                similarity(a+20*i,b+20*(m-1-j)),64*(int)matrix[qa[i]*20+qb[j]]};
            for (int r=0;r<CHANNELS;r++) {
                path above=zero,down=zero;
                if (j>=first && j<after) {
                    above=row[j].right[r];
                    down=row[j].down[r];
                }
                down=gap(down,above);
                horizontal[r]=gap(horizontal[r],left[r]);
                path match={diag[r].score+costs[r],diag[r].matches+1};
                path best=better(match,better(down,horizontal[r]));
                if (best.score<=0) best=zero;
                row[j].right[r]=left[r]=best;
                row[j].down[r]=down;
                peak[r]=better(peak[r],best);
                diag[r]=above;
            }
        }
        first=lo;
        after=hi;
    }
    for (int r=0;r<CHANNELS;r++) {
        result[2*r]=peak[r].score;
        result[2*r+1]=peak[r].matches;
    }
}

/* Dimensions, offsets, score bounds and IDs checked by profile_columns.align. */
int align_many(int count,int threads,int longest,int width,const float *values,
               const uint8_t *consensus,const int8_t *matrix,const int32_t *length,
               const int64_t *offset,const int32_t *pairs,int32_t *result) {
    if (count<0 || threads<1 || longest<1 || width<0) return 1;
    int failed=0;
    #pragma omp parallel num_threads(threads) reduction(|:failed)
    {
        state *row=malloc((size_t)longest*sizeof(*row));
        if (!row) failed=1;
        #pragma omp for schedule(dynamic,32)
        for (int i=0;i<count;i++) {
            if (!row) continue;
            int a=pairs[3*i],b=pairs[3*i+1],shift=pairs[3*i+2];
            int64_t x=offset[a],y=offset[b];
            compare(values+20*x,values+20*y,consensus+x,consensus+y,
                length[a],length[b],shift,width,matrix,result+6*i,row);
        }
        free(row);
    }
    return failed;
}
