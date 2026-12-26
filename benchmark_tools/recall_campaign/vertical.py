"""Species-postorder matching of HMM-supported lineages inside oversized components."""
from dataclasses import dataclass

import numpy as np
from numba import njit


@dataclass(frozen=True)
class Lineage:
    name:str
    gap:float=.05
    density:float=.25
    contrast:float=0.
    specificity:float=-np.inf
    score:float=1.
    weighting:str="direct"
    duplicate:float=np.inf
    maximum:int=200


def stem(sp,free,x,y,w,lca):
    active=(np.bincount(free)[free]==1)
    keep=active[x]&active[y]
    genes=np.unique(np.r_[x[keep],y[keep]]).astype(np.int32)
    x,y=np.searchsorted(genes,x[keep]),np.searchsorted(genes,y[keep])
    h=lca[sp[genes[x]],sp[genes[y]]]
    if np.any(h<=sp.max()):
        raise ValueError("Not cross-species")
    order=np.argsort(h,kind="stable")
    w=w[keep]
    return genes,[(x[m],y[m],w[m]) for m in np.split(order,np.flatnonzero(np.diff(h[order]))+1)] if len(x) else []


@njit(cache=True)
def best_two(a,b,w,total):
    best=np.zeros(total)
    second=np.zeros(total)
    winner=np.full(total,-1,np.int32)
    for k in range(len(a)):
        for i,j in ((a[k],b[k]),(b[k],a[k])):
            if w[k]>best[i]:
                second[i],best[i],winner[i]=best[i],w[k],j
            elif w[k]>second[i]:
                second[i]=w[k]
    return best,second,winner


def clade_edges(node,head,size,p):
    u,v,r=node
    score,gap,copy,agree,conflict,_=r.T
    good=(gap>=p.gap)&(copy>=p.specificity)&(score>=p.score)
    x,y=head[u[good]],head[v[good]]
    if np.any(x==y):
        raise ValueError("The ancestor must be visited after both child clades")
    w=score
    if p.weighting=="mutual":
        w=score*(1+gap)*(1+np.log1p(agree))/(1+conflict)
    elif p.weighting=="gap":
        w=score*(1+gap)
    keys=np.minimum(x,y).astype(np.int64)*len(head)+np.maximum(x,y)
    i=np.argsort(keys,kind="stable")
    unique,start,n=np.unique(keys[i],return_index=True,return_counts=True)
    a,b=np.divmod(unique,len(head))
    area=size[a]*size[b]
    strength=np.add.reduceat(w[good][i],start)/np.sqrt(area)
    if p.weighting=="peak":
        strength=np.maximum.reduceat(w[good][i],start)
    use=(size[a]+size[b]<=p.maximum)&(n>=p.density*area)
    return a[use],b[use],strength[use]


@njit(cache=True)
def merge_node(head,tail,nxt,size,left,right,pairlist,cap,representatives,extras):
    # Extras from one daughter clade are copied to the other side only.
    # There is no orthology assignment between two putative inparalogs.
    for j in range(len(representatives)):
        a,b=representatives[j],extras[j]
        if size[a]+size[b]+size[right[j]]>cap:
            continue
        nxt[tail[a]]=b
        tail[a]=tail[b]
        size[a]+=size[b]
        i=b
        while i!=-1:
            head[i]=a
            i=nxt[i]
    for k in range(len(left)):
        a,b=left[k],right[len(representatives)+k]
        i=a
        while i!=-1:
            j=b
            while j!=-1:
                pairlist.append((np.int64(i),np.int64(j)))
                j=nxt[j]
            i=nxt[i]
        nxt[tail[a]]=b
        tail[a]=tail[b]
        size[a]+=size[b]
        t=b
        while t!=-1:
            head[t]=a
            t=nxt[t]


@njit(cache=True)
def internal_best(x,y,score,head,match):
    w=np.zeros(len(match))
    for i in range(len(x)):
        a,b=head[x[i]],head[y[i]]
        if match[a]==b:
            w[a]=max(w[a],score[i])
        if match[b]==a:
            w[b]=max(w[b],score[i])
    return w


def infer(n,genes,nodes,p,internal=None):
    from numba.typed import List
    from numba import types
    head=np.arange(len(genes),dtype=np.int32)
    tail=head.copy()
    nxt=np.full(len(head),-1,np.int32)
    size=np.ones(len(head),np.int32)
    pairs=List.empty_list(types.UniTuple(types.int64,2))
    ne=0
    for node in nodes:
        a,b,w=clade_edges(node,head,size,p)
        if not len(w):
            continue
        best,second,winner=best_two(a,b,w,len(size))
        matched=(winner[a]==b)&(winner[b]==a)&(np.maximum(second[a],second[b])<=w*(1.-p.contrast))
        left,right=a[matched],b[matched]
        if not len(left):
            continue
        empty=np.empty(0,np.int64)
        anchors,extras,other=empty,empty,empty
        if internal is not None:
            # Only fold copies that share a best partner with a reciprocally assigned
            # anchor and have stronger within-lineage direct similarity to the anchor.
            chosen=np.zeros(len(head),bool)
            chosen[left]=chosen[right]=True
            ids=np.flatnonzero((winner>=0)&~chosen&chosen[winner])
            ids=ids[best[ids]>=.25*best[winner[ids]]]
            if len(ids):
                match=np.full(len(head),-1,np.int32)
                match[ids]=winner[winner[ids]]
                local=internal_best(*internal,head,match)
                active=local[ids]>=p.duplicate*best[winner[ids]]
                extras=ids[active]
                anchors=match[extras].astype(np.int64)
                other=winner[extras].astype(np.int64)
        merge_node(head,tail,nxt,size,left,np.r_[other,right],pairs,p.maximum,anchors,extras)
        ne+=len(extras)
    if len(pairs):
        # Numba's list implements indexed access, so convert inside compiled code.
        keys=packed_pairs(genes,pairs,n)
        keys.sort()
        if np.any(np.diff(keys)<=0):
            raise ValueError("Repeated call")
    else:
        keys=np.empty(0,np.int64)
    return genes[head],keys,ne


@njit(cache=True)
def packed_pairs(genes,pairs,n):
    keys=np.empty(len(pairs),np.int64)
    for k in range(len(pairs)):
        x,y=pairs[k]
        a,b=genes[x],genes[y]
        keys[k]=min(a,b)*n+max(a,b)
    return keys


def rules(multi):
    for density in (0.,.25,.50,.75):
        if multi:
            for dup in (.75,1.,1.25):
                for label,gap in (("broad",0.),("strict",.05)):
                    yield Lineage(f"{density}_{label}_{dup}",density=density,gap=gap,duplicate=dup)
        else:
            for name,params in (("raw",{}),("voted",dict(weighting="mutual")),("all",dict(gap=0.,score=0.)),
                    ("direct",dict(weighting="peak")),("copy",dict(specificity=0.)),
                    ("margin",dict(contrast=.10)),("specific",dict(specificity=0.,contrast=.10)),
                    ("strong",dict(gap=.15)),("unique",dict(specificity=0.,weighting="mutual"))):
                yield Lineage(f"{density}_{name}",density=density,**params)
