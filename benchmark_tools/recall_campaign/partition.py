"""Within-family partitions using normalized HMM distances and duplicate occupancy."""
from dataclasses import dataclass

import numpy as np
from numba import njit
from scipy.cluster.hierarchy import linkage

from scope import composition


def pools(pre, baseline, sp, limit=1000):
    size=np.bincount(baseline)
    shattered=(size[baseline]==1)&(np.bincount(pre)[pre]>1)
    # Avoid joining already assigned proteins during the rescue.
    g=np.where(shattered,pre+len(size),baseline)
    counts,species,high,_=composition(g,sp)
    original=(np.arange(len(counts))<len(size))
    use=(species>=2)&(counts<=limit)&((~original)|((counts>=4)&(high>1)))
    return np.where(use[g],g,-1).astype(np.int32),len(size)


def component_hits(group,hits):
    q,t,s=hits
    internal=[]
    for k in range(0,len(q),2000000):
        z=slice(k,k+2000000)
        u=group[q[z]]
        good=(u!=-1)&(u==group[t[z]])&(t[z]!=q[z])
        internal.append(np.flatnonzero(good)+k)
    ix=np.concatenate(internal)
    ix=ix[np.argsort(group[q[ix]],kind="stable")]
    internal_groups=group[q[ix]]
    return q[ix],t[ix],s[ix],internal_groups


def collapse_tree(genes,sp,raw,scale,kind,component,shattered):
    n=len(genes)
    bits=[1<<int(x) for x in sp[genes]]
    richness=len(set(sp[genes]))
    children=[]
    highest=np.full(2*n-1,scale)
    for i, (u,v,h,total) in enumerate(raw):
        u,v=int(u),int(v)
        a,b=bits[u],bits[v]
        height=scale-h
        bound=min(highest[u],highest[v])
        children.append((u,v,height,(a&b).bit_count(),(a|b).bit_count(),min(a.bit_count(),b.bit_count()),
                         richness,height/bound if bound>1e-12 else 1.,int(total),shattered,component))
        highest[n+i]=height
        bits.append(a|b)
    return np.asarray(children,float)


def hierarchy(pre,baseline,sp,hits,*,limit=1000,method="average"):
    g,offset=pools(pre,baseline,sp,limit)
    q,t,s,order=component_hits(g,hits)
    ix=np.flatnonzero(g>=0)
    ix=ix[np.argsort(g[ix],kind="stable")]
    components,start,size=np.unique(g[ix],return_index=True,return_counts=True)
    bounds=np.searchsorted(order,np.r_[components,len(baseline)*2])
    local=np.full(len(g),-1,np.int32)
    trees=[]
    total=len(g)
    for k,category in enumerate(components):
        genes=ix[start[k]:start[k]+size[k]]
        n=len(genes)
        local[genes]=np.arange(n,dtype=np.int32)
        z=slice(bounds[k],bounds[k+1])
        a,b=local[q[z]],local[t[z]]
        left,right=np.minimum(a,b).astype(np.int64),np.maximum(a,b)
        condensed=np.zeros(n*(n-1)//2)
        np.maximum.at(condensed,left*n-left*(left+1)//2+right-left-1,s[z])
        scale=condensed.max(initial=0.)
        links=linkage(scale-condensed,method=method)
        tree=collapse_tree(genes,sp,links,scale,method,int(category),int(category>=offset))
        pairs=tree[:,:2].astype(np.int32)
        tree[:,:2]=np.r_[genes,np.arange(total,total+n-1)][pairs]
        total+=n-1
        trees.append(tree)
    rows=np.concatenate(trees) if trees else np.empty((0,11))
    return dict(left=rows[:,0].astype(np.int32),right=rows[:,1].astype(np.int32),
        score=rows[:,2],shared=rows[:,3].astype(np.int32),union=rows[:,4].astype(np.int32),
        minor=rows[:,5].astype(np.int32),total=rows[:,6].astype(np.int32),ratio=rows[:,7],
        count=rows[:,8].astype(np.int32),shattered=rows[:,9].astype(bool),group=rows[:,10].astype(np.int32),
        active=g,offset=np.array(offset))


@njit(cache=True)
def cuts(n,left,right,cut,recursive):
    blocked=np.zeros(n+len(left),np.bool_)
    label=np.arange(n+len(left),dtype=np.int32)
    for i in range(len(left)):
        blocked[n+i]=cut[i] or (recursive and (blocked[left[i]] or blocked[right[i]]))
    for i in range(len(left)-1,-1,-1):
        if label[n+i] != n+i or not blocked[n+i]:
            label[left[i]]=label[n+i]
            label[right[i]]=label[n+i]
    return label[:n]


@dataclass(frozen=True)
class Split:
    name:str
    restore:bool=True
    revise:bool=True
    shared:int=2
    coverage:float=0.
    balance:float=0.
    spread:float=0.
    ratio:float=1.01
    floor:float=0.
    recursive:bool=True


def apply(base,tree,rule):
    shared=tree["shared"]
    split=((shared>=rule.shared)&(shared>=rule.coverage*tree["total"])
           &(shared>=rule.balance*tree["minor"])&(shared>=rule.spread*tree["union"])
           &(tree["ratio"]<=rule.ratio))
    cut=split|(tree["score"]<=rule.floor+1e-12)
    labels=cuts(len(base),tree["left"],tree["right"],cut,rule.recursive)
    active=tree["active"]
    use=(active>=0)&np.where(active>=tree["offset"],rule.restore,rule.revise)
    return np.where(use,labels+len(base),base)


def variants():
    yield Split("recover",revise=False)
    yield Split("repartition",restore=False)
    for k in (1,2,3,4):
        for name,extra in (("all",{}),("root",dict(recursive=False)),
                           ("broad",dict(coverage=.25)),("balanced",dict(balance=.6)),
                           ("spread",dict(spread=.25)),("near",dict(ratio=.8)),("floor",dict(floor=.5))):
            yield Split(f"{name}{k}",shared=k,**extra)
