"""R058. Reassemble disjoint reciprocal components, vetoing contradictory paralogs."""
from dataclasses import dataclass

import numpy as np
from numba import njit


@dataclass(frozen=True)
class Policy:
    name:str
    gap:float=.05
    score:float=1.
    copy:float=-np.inf
    length:float=.0
    conflict:float=0.
    density:float=.50
    voters:float=0.
    ordering:str="shared"


@njit(cache=True)
def stitch(sp,x,y,edges,order,primary,reject,density,coverage):
    """Linked components; each admitted member occupies exactly one species."""
    n=len(sp)
    head=np.arange(n,dtype=np.int32)
    tail=head.copy()
    size=np.ones(n,np.int32)
    nxt=np.full(n,-1,np.int32)
    for i in order:
        a,b=head[x[i]],head[y[i]]
        if a==b:
            continue
        total=0
        block=False
        left=a
        support=0
        while left>=0:
            right=b
            covered=False
            while right>=0:
                if sp[left]==sp[right]:
                    block=True
                    break
                p,q=primary[left,sp[right]],primary[right,sp[left]]
                if ((p>=0 and reject[p] and y[p]!=right and x[p]!=right) or
                    (q>=0 and reject[q] and y[q]!=left and x[q]!=left)):
                    block=True
                    break
                if p>=0 and p==q and edges[p]:
                    total+=1
                    covered=True
                right=nxt[right]
            if block:
                break
            if covered:
                support+=1
            left=nxt[left]
        if block or total<density*size[a]*size[b] or support<coverage*size[a]:
            continue
        if coverage:
            right=b
            support=0
            while right>=0:
                left=a
                while left>=0:
                    p=primary[left,sp[right]]
                    if p>=0 and p==primary[right,sp[left]] and edges[p]:
                        support+=1
                        break
                    left=nxt[left]
                right=nxt[right]
            if support<coverage*size[b]:
                continue
        if size[a]<size[b] or (size[a]==size[b] and a>b):
            a,b=b,a
        i=b
        while i>=0:
            head[i]=a
            i=nxt[i]
        nxt[tail[a]]=b
        tail[a]=tail[b]
        size[a]+=size[b]
    return head


def prep(sp,free,x,y,w,length):
    unique=np.bincount(free)[free]==1
    orig=np.unique(np.r_[x,y])
    active=orig[unique[orig]]
    both=unique[x]&unique[y]
    x,y=np.searchsorted(active,x[both]),np.searchsorted(active,y[both])
    tax=sp[active]
    primary=np.full((len(active),int(sp.max())+1),-1,np.int32)
    indices=np.arange(len(x))
    primary[x,tax[y]]=indices
    primary[y,tax[x]]=indices
    if np.sum(primary>=0)!=2*len(x):
        raise ValueError("Not a unique reciprocal assignment")
    score,gap,copy,votes,opp,maximum=w[both].T
    orders={}
    for name,value in (("shared",score*(1+gap)*(1+np.log1p(votes))/(1+opp)),
                       ("direct",score),("contrast",score*np.maximum(gap,.01)),
                       ("joint",score*(1+gap)*(1+np.log1p(votes))/(1+np.log1p(opp)))):
        orders[name]=np.lexsort((y,x,-value))
    return active,tax,x,y,w[both],length[both],primary,orders


def assign(prepared,rule):
    active,tax,x,y,w,length,primary,orders=prepared
    score,gap,copy,agreement,opposed,maximum=w.T
    eligible=(gap>=rule.gap)&(score>=rule.score)&(copy>=rule.copy)&(length>=rule.length)
    reject=gap>=rule.conflict
    order=orders[rule.ordering]
    roots=stitch(tax,x,y,eligible,order[eligible[order]],primary,reject,rule.density,rule.voters)
    sizes=np.bincount(roots,minlength=len(active))
    use=np.flatnonzero(sizes[roots]>1)
    used=use[np.argsort(roots[use],kind="stable")]
    offsets=np.cumsum(sizes[sizes>1])
    if not len(used):
        return []
    return [tuple(g.tolist()) for g in np.split(active[used],offsets[:-1])]


def policies():
    for density in (0.,.25,.50,.75):
        for cutoff in (0.,.05,.15):
            for key,kwargs in (("standard",{}),("dense",dict(voters=1.)),
                               ("direct",dict(ordering="direct")),("joint",dict(ordering="joint")),
                               ("contrast",dict(ordering="contrast")),("specific",dict(copy=0.)),
                               ("covered",dict(voters=.60)),("length",dict(length=.75)),
                               ("margin",dict(gap=.15)),("relative",dict(gap=0.,copy=0.)),
                               ("loose",dict(score=0.,gap=0.)),("relaxed",dict(gap=.02))):
                yield Policy(f"{round(density*100)}_{round(cutoff*100)}_{key}",
                             density=density,conflict=cutoff,**kwargs)
