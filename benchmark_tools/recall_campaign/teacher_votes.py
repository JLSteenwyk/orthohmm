"""R209: competing matches and consistency across previously recovered islands."""
import numpy as np
from numba import njit


@njit(cache=True)
def rival(x,y,sp,value):
    # Local per-taxon runner-up, including earlier accepted partners.
    left=np.concatenate((x,y))
    right=np.concatenate((y,x))
    keys=left.astype(np.int64)*(sp.max()+1)+sp[right]
    order=np.argsort(keys)
    best=np.zeros(len(x),np.float64)
    n=len(x)
    at=0
    while at<len(keys):
        end=at
        peak=other=0.
        while end<len(keys) and keys[order[end]]==keys[order[at]]:
            v=value[order[end]%n]
            if v>=peak:
                other=peak
                peak=v
            elif v>other:
                other=v
            end+=1
        for i in range(at,end):
            k=order[i]%n
            alt=peak if value[k]!=peak else other
            best[k]=max(best[k],alt)
        at=end
    return best


def between(x,y,g):
    a,b=g[x],g[y]
    key=np.minimum(a,b).astype(np.int64)*(int(g.max())+1)+np.maximum(a,b)
    labels,ix,count=np.unique(key,return_inverse=True,return_counts=True)
    return ix,count


def proposals(score,margin,index,count,threshold):
    clear=margin>0.
    strong=margin>=.15
    votes=(score>=threshold)
    best=(votes&clear)
    total=np.bincount(index[best],minlength=len(count))
    low=np.bincount(index[score<.5],minlength=len(count))
    weak=np.bincount(index[score<.2],minlength=len(count))
    contrary=np.bincount(index[margin<-.15],minlength=len(count))
    return dict(best=best,gap=votes&strong,wide=votes&(margin>=.35),
            clean=best&(low==0)[index],veto=best&(weak==0)[index],
            no_opposition=best&(contrary==0)[index],agree=votes&(total*2>=count)[index],
            all_strong=votes&(total==count)[index],
            concordant=best&((weak==0)&(total*3>=count))[index],
            gap_clean=votes&strong&(low==0)[index],
            multiple=votes&((total>=2)&(contrary==0))[index])
