"""Use repeated independent clade pairs to detect mixed orthogroups without a guide tree."""
import numpy as np
from numba import njit
from orthohmm import recovery_evidence as rec


@njit(cache=True)
def backbone(g,sp,h):
    rows=[]
    for a in range(len(g)):
        for i in range(h.offsets[a],h.offsets[a+1]):
            b=h.target[i]
            if b<=a or g[a]!=g[b] or sp[a]==sp[b]:
                continue
            j=rec._find(sp,h,b,sp[a])
            if j>=0 and h.target[j]==a:
                gap=1.-max(h.runner_up[i]/h.score[i],h.runner_up[j]/h.score[j])
                rows.append((a,b,gap))
    x=np.empty(len(rows),np.int32)
    y=np.empty_like(x)
    w=np.empty(len(rows))
    for i in range(len(rows)):
        x[i],y[i],w[i]=rows[i]
    return x,y,w


@njit(cache=True)
def components(n,x,y,gaps,threshold):
    head=np.arange(n,dtype=np.int32)
    counts=np.ones(n,np.int32)
    for i in range(len(x)):
        if gaps[i]<threshold:
            continue
        a,b=x[i],y[i]
        while a!=head[a]:
            a=head[a]
        while b!=head[b]:
            b=head[b]
        if a==b:
            continue
        if counts[a]<counts[b] or (counts[a]==counts[b] and b<a):
            a,b=b,a
        head[b]=a
        counts[a]+=counts[b]
    for i in range(n):
        while head[i]!=head[head[i]]:
            head[i]=head[head[i]]
    return head


def cores(g,sp,comp):
    # Count distinct shared taxa, not just duplicate copies in a single taxon.
    n=len(comp)
    width=int(sp.max())+1
    u,count=np.unique(comp.astype(np.int64)*width+sp,return_counts=True)
    parent,species=np.divmod(u,width)
    taxa=np.bincount(parent,minlength=n)
    sizes=np.bincount(comp,minlength=n)
    major=np.full(len(g),-1,np.int32)
    labels=np.flatnonzero(taxa>=2)
    order=labels[np.lexsort((labels,-sizes[labels],-taxa[labels],g[labels]))]
    _,i=np.unique(g[order],return_index=True)
    major[g[order[i]]]=order[i]
    anchor=major[g]
    match=anchor[parent].astype(np.int64)*width+species
    both=(u!=match)&np.isin(match,u,assume_unique=False)
    shared=np.bincount(parent[both],minlength=n)
    # Every gene outside these cores must be placed explicitly.
    return anchor,shared,taxa,sizes


@njit(cache=True)
def assign(sp,g,comp,anchor,shared,taxa,size,h,min_shared,coverage,strategy):
    n=len(g)
    chosen=(shared>=min_shared)&(shared>=taxa*coverage)
    affected=np.zeros(n,np.bool_)
    for i in range(n):
        if chosen[i]:
            affected[g[i]]=True
    result=g.copy()
    for i in range(n):
        if not affected[g[i]]:
            continue
        a=anchor[i]
        if chosen[comp[i]] or comp[i]==a:
            result[i]=comp[i]+n
        else:
            result[i]=a+n
            if strategy==0:
                continue
            best=0.
            for k in range(h.offsets[i],h.offsets[i+1]):
                t=h.target[k]
                b=comp[t]
                if g[t]!=g[i] or not (chosen[b] or b==a):
                    continue
                if strategy==2 and sp[t]==sp[i]:
                    continue
                if h.score[k]>best:
                    best=h.score[k]
                    result[i]=b+n
    return result


def choices(g,sp,h,edges):
    for cutoff in (0.,.05,.15,.25):
        comp=components(len(sp),*edges,cutoff)
        markers=cores(g,sp,comp)
        for threshold in (3,5,8,10,15):
            for strategy,fraction in ((0,0.),(1,0.),(1,.75),(1,1.),(2,.5)):
                name=f"{cutoff}_{threshold}_{strategy}_{fraction}"
                yield name,assign(sp,g,comp,*markers,h,threshold,fraction,strategy)
