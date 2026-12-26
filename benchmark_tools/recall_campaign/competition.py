"""Competing family evidence and score-dependent protection of unassigned genes."""
from dataclasses import dataclass

import numpy as np
from numba import njit
from bridge import unite


@dataclass(frozen=True)
class Limits:
    name:str
    min_length:float=.75
    gap:float=.15
    low:float=1.5
    solo:float=0.
    backup:float=0.
    specific:bool=False
    no_orphan:bool=False
    unique:bool=False
    reciprocal:bool=False
    support:float=0.
    scale:str="average"
    separation:float=0.
    cap:int=200


@njit(cache=True)
def rivals(a,b,w,masks):
    """Ratio to the strongest incident alternative overlapping a proposed partner."""
    n=len(masks)
    seen=np.full(n,-1,np.int32)
    child=np.empty(2*len(a),np.int32)
    link=np.empty_like(child)
    weight=np.empty(len(child))
    for j in range(len(a)):
        for t,u,v in ((2*j,a[j],b[j]),(2*j+1,b[j],a[j])):
            child[t]=v
            link[t]=seen[u]
            seen[u]=t
            weight[t]=w[j]
    margin=np.ones(len(a))
    for i in range(len(a)):
        for u,v in ((a[i],b[i]),(b[i],a[i])):
            t=seen[u]
            while t!=-1:
                if child[t]!=v:
                    for k in range(masks.shape[1]):
                        if masks[v,k]&masks[child[t],k]:
                            margin[i]=min(margin[i],1.-weight[t]/w[i])
                            break
                t=link[t]
    return margin


def calibrate(groups,size,rich,high,data,lengths):
    x,y=data["x"],data["y"]
    a,b=groups[x],groups[y]
    age=(size[a]+size[b])/(rich[a]+rich[b])
    length=np.minimum(lengths[x],lengths[y])/np.maximum(lengths[x],lengths[y])
    single=(size[a]==1)|(size[b]==1)
    twin=(size[a]==1)&(size[b]==1)
    return dict(age=age,length=length,single=single,twin=twin,
                peak=np.maximum(high[a],high[b]),order=np.argsort(data["pair"],kind="stable"),
                weight=data["score"]*(1.+data["gap"])*(1.+data["reciprocal"]))


def links(size,masks,data,z,p):
    lo=z["age"]<=p.low
    single=z["single"]
    if p.scale=="single":
        lo=single
    elif p.scale=="copies":
        lo=z["peak"]<=p.low
    valid=(data["gap"]>=np.where(lo,p.gap,.25))&(z["length"]>=np.where(lo,p.min_length,.75))
    valid&=(~data["split"])&(data["score"]>=np.where(single,p.solo,p.backup))
    if p.specific:
        valid&=(~single)|(data["copy"]>=0)
    if p.unique:
        valid&=data["copy"]>=0
    if p.no_orphan:
        valid&=~z["twin"]
    if p.reciprocal:
        valid&=(~single)|data["reciprocal"]
    ix=z["order"][valid[z["order"]]]
    if not len(ix):
        return (np.empty(0,np.int64),)*2+(np.empty(0),)
    key,pos,num=np.unique(data["pair"][ix],return_index=True,return_counts=True)
    a,b=np.divmod(key,len(size))
    area=np.sqrt(size[a]*size[b])
    strength=np.add.reduceat(z["weight"][ix],pos)/area
    demand=np.where(lo[ix[pos]],p.support,.25)
    use=num>=demand*area
    return a[use],b[use],strength[use]


def assemble(groups,size,masks,evidence,rule):
    a,b,w=evidence
    if rule.separation:
        score=rivals(a,b,w,masks)
        take=score>=rule.separation
        a,b,w=a[take],b[take],w[take]
    i=np.lexsort((b,a,-w))
    root,mask,n=unite(a[i],b[i],size,masks,False,None,None,rule.cap)
    return root[groups],mask[groups],n,int(np.count_nonzero(root!=np.arange(len(size))))


def proposals():
    for label,base in (("average",{}),("low",dict(min_length=.50)),("single",dict(scale="single")),
                       ("two",dict(scale="copies",low=2.)),("simple",dict(low=1.)),
                       ("full",dict(low=np.inf,min_length=.50,gap=.30))):
        for title,kw in (("ordinary",{}),("specific",dict(specific=True)),("no_twin",dict(no_orphan=True)),
                    ("mutual",dict(reciprocal=True)),("no_rival",dict(unique=True)),
                    ("peer",dict(solo=1.)),("high",dict(solo=1.5)),("confident",dict(solo=2.)),
                    ("family",dict(backup=1.)),("balanced",dict(backup=1.,solo=1.)),
                    ("tail",dict(solo=.75)),("weak",dict(solo=.5)),
                    ("low_support",dict(support=.20)),("strong",dict(support=.5))):
            for t in ((0.,.15,.5) if title in ("ordinary","specific","mutual","family","balanced") else (0.,)):
                yield Limits(f"{label}_{title}_{round(100*t)}",**base,**kw,separation=t)
