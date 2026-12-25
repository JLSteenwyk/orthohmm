"""R024: consensus across MSA profile hits for disjoint taxa, outside the Leiden graph."""
from dataclasses import dataclass

import numpy as np
from numba import njit

from bridge import unite


@njit(cache=True)
def medians(part,lengths):
    ix=np.argsort(part)
    sizes=np.bincount(part)
    cursor=0
    out=np.zeros(len(sizes))
    for k,n in enumerate(sizes):
        if n>0:
            out[k]=np.median(lengths[ix[cursor:cursor+n]])
        cursor+=n
    return out


def project(seed,groups):
    """Map each source profile to a destination only with a strict majority."""
    n=int(groups.max())+1
    total=np.bincount(seed)
    key,num=np.unique(seed.astype(np.int64)*n+groups,return_counts=True)
    pid,g=np.divmod(key,n)
    dominant=num>total[pid]//2
    mapping=np.full(len(total),-1,np.int32)
    mapping[pid[dominant]]=g[dominant]
    purity=np.zeros(len(total))
    purity[pid[dominant]]=num[dominant]/total[pid[dominant]]
    return mapping,purity


def propose(pre,seed,groups,sp,lengths,h,size,rich,mask):
    mapping,purity=project(seed,groups)
    x=h["gene"]
    p=h["profile"]
    y=mapping[p]
    src=groups[x]
    median=medians(seed,lengths)[p]
    normalized=h["score"]/np.sqrt(lengths[x].astype(float)*median)
    scaled=h["score"]/np.maximum(h["floor"][p],1.)
    similarity=np.minimum(median,lengths[x])/np.maximum(median,lengths[x])
    outside=(src!=y)&(y>=0)&(purity[p]>=.8)
    best=np.zeros(len(groups))
    np.maximum.at(best,x[outside],normalized[outside])
    ok=outside&(best[x]==normalized)&(size[y]>1)
    free=(size[groups]==1)&(np.bincount(pre)[pre]>1)
    ok&=~free[x]
    ok&=~np.any(mask[src]&mask[y],axis=1)
    # A query gene votes once even if several profiles predict the same score.
    ix=np.flatnonzero(ok)
    order=np.lexsort((p[ix],y[ix],x[ix]))
    ix=ix[order]
    ix=ix[np.unique(x[ix],return_index=True)[1]]
    a,b=src[ix],y[ix]
    return dict(x=x[ix],source=a,target=b,profile=p[ix],purity=purity[p[ix]],
                normalized=normalized[ix],ratio=scaled[ix],length=similarity[ix],
                key=np.minimum(a,b).astype(np.int64)*len(size)+np.maximum(a,b))


@dataclass(frozen=True)
class Criteria:
    name:str
    normalized:float=.5
    length:float=.5
    minimum:float=0.
    two_way:bool=False
    min_votes:int=1
    support:float=0.
    exclusive:bool=False
    unambiguous:bool=False


def designs():
    for ratio in (0.,.5,1.):
        for kind,extra in (("any",{}),("paired",dict(exclusive=True)),("twoway",dict(two_way=True)),
                           ("broad",dict(support=.5)),("multi",dict(min_votes=2)),
                           ("exact",dict(unambiguous=True)),("matched",dict(length=.75)),
                           ("high",dict(normalized=1.)),("verified",dict(normalized=1.,length=.75,min_votes=2))):
            yield Criteria(f"{kind}_{ratio}",minimum=ratio,**extra)


def link(groups,mask,size,evidence,rule):
    src=evidence["source"]
    keep=((evidence["normalized"]>=rule.normalized)&(evidence["length"]>=rule.length)&
          (evidence["ratio"]>=rule.minimum))
    if rule.unambiguous:
        keep&=evidence["purity"]==1.
    if not keep.any():
        return groups,np.zeros(len(groups),bool),0,0
    ix=np.flatnonzero(keep)
    ix=ix[np.argsort(evidence["key"][ix],kind="stable")]
    group,start,counts=np.unique(evidence["key"][ix],return_index=True,return_counts=True)
    a,b=np.divmod(group,len(size))
    w=evidence["normalized"][ix]*(1.+np.minimum(1.,evidence["ratio"][ix]))
    val=np.add.reduceat(w,start)/np.sqrt(size[a]*size[b])
    valid=(counts>=rule.min_votes)&(counts>=rule.support*np.minimum(size[a],size[b]))
    if rule.two_way:
        valid&=np.minimum.reduceat(src[ix],start)!=np.maximum.reduceat(src[ix],start)
    order=np.flatnonzero(valid)
    order=order[np.lexsort((b[order],a[order],-val[order]))]
    roots,changed,npairs=unite(a[order],b[order],size,mask,rule.exclusive,None,None,200)
    return roots[groups],changed[groups],npairs,int((roots!=np.arange(len(roots))).sum())
