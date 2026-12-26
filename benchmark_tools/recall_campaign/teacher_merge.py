"""Test copy-capped unions with only directly supported new pair calls."""
import numpy as np
from numba import njit


def inventory(g,sp,keys):
    n=len(g)
    left,right=np.divmod(keys,n)
    if np.any(g[left]==g[right]) or np.any(sp[left]==sp[right]):
        raise ValueError("Within-group or within-species prediction")
    ids=np.unique(np.r_[g[left],g[right]])
    index=np.full(int(g.max())+1,-1,np.int32)
    index[ids]=np.arange(len(ids))
    local=index[g]
    live=local>=0
    counts=np.zeros((len(ids),int(sp.max())+1),np.int16)
    np.add.at(counts,(local[live],sp[live]),1)
    if counts.max(initial=0)>1:
        raise ValueError("Source not single-copy")
    return ids,local,counts,local[left],local[right]


@njit(cache=True)
def combine(counts,a,b,order,limit):
    n=len(counts)
    roots=np.arange(n,dtype=np.int32)
    size=np.ones(n,np.int32)
    joins=0
    for k in order:
        i,j=a[k],b[k]
        while roots[i]!=i:
            i=roots[i]
        while roots[j]!=j:
            j=roots[j]
        if i==j:
            continue
        blocked=False
        for col in range(counts.shape[1]):
            if counts[i,col]+counts[j,col]>limit:
                blocked=True
                break
        if blocked:
            continue
        if size[i]<size[j] or (size[i]==size[j] and i>j):
            i,j=j,i
        size[i]+=size[j]
        roots[j]=i
        counts[i]+=counts[j]
        joins+=1
    for i in range(n):
        while roots[i]!=roots[roots[i]]:
            roots[i]=roots[roots[i]]
    return roots,joins


def selected(g,keys,state,order,cap):
    ids,local,counts,a,b=state
    roots,joins=combine(counts.copy(),a,b,order,cap)
    out=g.copy()
    active=local>=0
    out[active]=ids[roots[local[active]]]
    accepted=order[roots[a[order]]==roots[b[order]]]
    return out,np.sort(keys[accepted]),joins
