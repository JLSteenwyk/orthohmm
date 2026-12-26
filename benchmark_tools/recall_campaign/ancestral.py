"""In-clade duplication grafts change root-family membership, not ortholog calls."""
from dataclasses import dataclass

import numpy as np
from numba import njit
from graft import locations
from scope import composition


@njit(cache=True)
def outside(n,q,t,s,g):
    best=np.zeros(n)
    second=np.zeros(n)
    gene=np.full(n,-1,np.int32)
    other=np.full(n,-1,np.int32)
    for k in range(len(q)):
        a,b=q[k],t[k]
        if g[a]==g[b]:
            continue
        if s[k]>best[a]:
            if gene[a]!=-1 and g[gene[a]]!=g[b]:
                second[a],other[a]=best[a],gene[a]
            gene[a],best[a]=b,s[k]
        elif s[k]>second[a] and gene[a]!=-1 and g[gene[a]]!=g[b]:
            other[a],second[a]=b,s[k]
    return best,second,gene


@njit(cache=True)
def same_taxon(n,q,t,s,g,sp):
    best=np.zeros(n)
    second=np.zeros(n)
    gene=np.full(n,-1,np.int32)
    for k in range(len(q)):
        a,b=q[k],t[k]
        if g[a]==g[b] or sp[a]!=sp[b]:
            continue
        if s[k]>best[a]:
            if gene[a]!=-1 and g[gene[a]]!=g[b]:
                second[a]=best[a]
            gene[a],best[a]=b,s[k]
        elif s[k]>second[a] and gene[a]!=-1 and g[gene[a]]!=g[b]:
            second[a]=s[k]
    return best,second,gene


def identify(old,pre,seq,can,g,sp,lca,lengths,hits,within=False):
    sizes,rich,high,masks=composition(g,sp)
    loc=locations(g,sp,len(sizes),lca)
    # Do not reassociate split candidates or undo protective copy separation.
    invalid=(np.bincount(can)[can]!=np.bincount(old)[old])|((np.bincount(seq)[seq]==1)&(np.bincount(pre)[pre]>1))
    allow=np.ones(len(sizes),bool)
    allow[g[invalid]]=False
    if within:
        score,second,target=same_taxon(len(g),*hits,g,sp)
    else:
        score,second,target=outside(len(g),*hits,g)
    idx=np.flatnonzero(target>=0)
    a,b=g[idx],g[target[idx]]
    use=allow[a]&allow[b]&(lca[loc[a],loc[b]]!=len(lca)-1)&np.any(masks[a]&masks[b],axis=1)
    x,y=idx[use],target[idx[use]]
    u,v=g[x],g[y]
    return dict(size=sizes,taxa=rich,key=np.minimum(u,v).astype(np.int64)*len(sizes)+np.maximum(u,v),
               src=u,x=x,y=y,score=score[x],ratio=np.minimum(lengths[x],lengths[y])/np.maximum(lengths[x],lengths[y]),
               gap=1-second[x]/score[x],same=sp[x]==sp[y],rbh=target[y]==x,partner=(target[y]>=0)&(g[target[y]]==u))


@dataclass(frozen=True)
class Rule:
    label:str
    score:float=1.
    length:float=.5
    margin:float=.1
    frequency:float=.25
    same:int=0
    mutual:bool=False
    paired:bool=True
    shared:bool=True
    distinct:int=1
    isolated:bool=True
    cap:int=200


def edges(z,p):
    use=(z["ratio"]>=p.length)&(z["score"]>=p.score)&(z["gap"]>=p.margin)
    if p.mutual:
        use&=z["partner"]
    size=z["size"]
    idx=np.flatnonzero(use)
    if not len(idx):
        return np.array([],np.int32),np.array([],np.int32)
    key=z["key"][idx]
    j=np.argsort(key,kind="stable")
    unique,start,num=np.unique(key[j],return_index=True,return_counts=True)
    a,b=np.divmod(unique,len(size))
    pos=idx[j]
    w=z["score"][pos]*(1+z["gap"][pos])
    strength=np.add.reduceat(w,start)/np.sqrt(size[a]*size[b])
    keep=(num>=p.frequency*(size[a]+size[b]))&(num>=p.distinct)
    if p.paired:
        keep&=np.minimum.reduceat(z["src"][pos],start)!=np.maximum.reduceat(z["src"][pos],start)
    if p.shared:
        keep&=(z["taxa"][a]+z["taxa"][b])>=3
    if p.same:
        keep&=np.add.reduceat(z["same"][pos].astype(int),start)>=p.same
    chosen=np.flatnonzero(keep)
    i=chosen[np.lexsort((b[chosen],a[chosen],-strength[chosen]))]
    return a[i],b[i]


@njit(cache=True)
def join(a,b,sizes,isolated,cap):
    # Each original edge is below one of the root's child clades.
    # Connectivity cannot cross those basal clades.
    parent=np.arange(len(sizes),dtype=np.int32)
    used=np.zeros(len(sizes),np.bool_)
    n=sizes.copy()
    for i in range(len(a)):
        x,y=a[i],b[i]
        while x!=parent[x]:
            x=parent[x]
        while y!=parent[y]:
            y=parent[y]
        if x==y or (isolated and (used[x] or used[y])) or n[x]+n[y]>cap:
            continue
        if n[x]<n[y] or (n[x]==n[y] and y<x):
            x,y=y,x
        parent[y]=x
        n[x]+=n[y]
        used[x]=True
        used[y]=True
    for i in range(len(parent)):
        while parent[i]!=parent[parent[i]]:
            parent[i]=parent[parent[i]]
    return parent


def policies():
    for fraction in (.0,.25,.50,.75):
        for floor in (0.,1.,2.):
            for name,options in (("simple",{}),("mutual",dict(mutual=True)),("within",dict(same=1)),
                  ("diverse",dict(distinct=4)),("multiple",dict(isolated=False)),("broad",dict(shared=False)),
                  ("unclear",dict(margin=0.)),("loose",dict(paired=False)),("specific",dict(margin=.25)),
                  ("close",dict(length=.75)),("ratio",dict(length=.90)),("internal",dict(same=2,mutual=True))):
                yield Rule(f"{name}_{floor}_{fraction}",score=floor,frequency=fraction,**options)
