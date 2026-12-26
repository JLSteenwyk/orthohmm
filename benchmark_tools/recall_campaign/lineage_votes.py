"""R202: only split complete, independently placeable paralog sets."""
import numpy as np
from numba import njit
from backbone import cores
from parallel_support import define


def coverage(g,sp,fixed,comp):
    width=int(sp.max())+1
    pool=g.astype(np.int64)*width+sp
    taxa=np.bincount(np.unique(pool)//width,minlength=len(g))
    # Only materialize observed group-species combinations.
    other,ix=np.unique(pool[fixed],return_inverse=True)
    lo=np.full(len(other),len(g),np.int32)
    hi=np.full(len(other),-1,np.int32)
    np.minimum.at(lo,ix,comp[fixed])
    np.maximum.at(hi,ix,comp[fixed])
    both=other[lo!=hi]
    return np.isin(pool,both),np.bincount(both//width,minlength=len(g)),taxa


@njit(cache=True)
def place(g,sp,comp,fixed,change,h,both):
    n=len(g)
    dst=comp.copy()
    total=np.zeros(n,np.int32)
    best=np.zeros(n,np.int32)
    votes=np.zeros(n,np.int32)
    for i in range(n):
        if fixed[i] or not change[g[i]]:
            continue
        a,b=h.offsets[i],h.offsets[i+1]
        for j in range(a,b):
            t=h.target[j]
            if sp[t]==sp[i] or g[t]!=g[i] or not fixed[t] or not both[t]:
                continue
            if h.score[j]<=0. or h.runner_up[j]>.95*h.score[j]:
                continue
            k=comp[t]
            votes[k]+=1
            total[i]+=1
            if votes[k]>best[i]:
                best[i]=votes[k]
                dst[i]=k
        for j in range(a,b):
            votes[comp[h.target[j]]]=0
    return dst,best,total


def plans(g,sp,h,comp):
    major,shared,taxa,_=cores(g,sp,comp)
    _,change,fixed=define(g,comp,major,shared,taxa,10)
    both,bcount,pool=coverage(g,sp,fixed,comp)
    dst,best,total=place(g,sp,comp,fixed,change,h,both)
    residual=change[g]&~fixed
    n=len(g)
    # No reassignments on equal votes. A single veto protects the entire group.
    for minimum,ratio in ((0,1.),(1,1.),(2,1.),(3,1.),(3,.75),(5,.6)):
        ok=change.copy()
        veto=residual if not minimum else residual&((best<minimum)|(best<ratio*total))
        ok[g[veto]]=False
        for half in (False,True):
            if minimum==0 and half:
                continue
            selected=ok&(2*bcount[:len(ok)]>=pool[:len(ok)]) if half else ok
            yield f"v{minimum}_{ratio}_{int(half)}",np.where(selected[g],dst+n,g),int(selected.sum())
