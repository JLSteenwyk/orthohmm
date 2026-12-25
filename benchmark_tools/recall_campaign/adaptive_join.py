"""R046: loosen length/coverage requirements only for low-copy disjoint families."""
from dataclasses import dataclass

import numpy as np
from bridge import unite


@dataclass(frozen=True)
class Adaptive:
    name:str
    low:str="single"
    length:float=.5
    minimum:float=0.
    gap:float=.15
    nodup:bool=False
    density:float=0.
    strict:str="ordinary"
    cap:int=200


def designs():
    for shape in ("single","two","average","leaf","dyad","independent","underrepresented"):
        for strict in ("ordinary","coherent"):
            for mode,params in (("broad",{}),("similar",dict(length=.65)),("matched",dict(length=.75)),
                          ("gap",dict(gap=.25)),("peak",dict(minimum=1.5)),("peers",dict(nodup=True)),
                          ("relaxed",dict(length=.25)),("long",dict(length=.25,nodup=True)),
                          ("conserved",dict(length=0.,minimum=2.)),("direct",dict(density=.25))):
                yield Adaptive(f"{shape}_{strict}_{mode}",low=shape,strict=strict,**params)


def features(groups,size,rich,high,data,lengths):
    x,y=data["x"],data["y"]
    a,b=groups[x],groups[y]
    if np.any(a==b):
        raise ValueError("Within component link")
    length=np.minimum(lengths[x],lengths[y])/np.maximum(lengths[x],lengths[y])
    choices={
        "single":(high[a]==1)&(high[b]==1),
        "two":(high[a]<=2)&(high[b]<=2),
        "average":(size[a]+size[b]<=1.5*(rich[a]+rich[b])),
        "leaf":(np.minimum(size[a],size[b])==1),
        "dyad":(np.maximum(size[a],size[b])<=2),
        "independent":(high[a]==1)|(high[b]==1),
        "underrepresented":(size[a]+size[b]<=2*(rich[a]+rich[b]))&(np.minimum(size[a],size[b])<=3),
    }
    weight=data["score"]*(1.+data["gap"])*(1.+data["reciprocal"])
    return length,choices,weight,np.argsort(data["pair"],kind="stable")


def adaptive(groups,mask,size,data,prepared,rule):
    length,choices,weight,order=prepared
    low=choices[rule.low]
    support=(data["gap"]>=rule.gap)&(length>=rule.length)&(data["score"]>=rule.minimum)
    if rule.nodup:
        support&=data["copy"]>=0
    stringent=(data["gap"]>=.25)&(length>=.75)
    if rule.strict=="coherent":
        stringent&=(data["copy"]>=0)
    keep=np.where(low,support,stringent)&~data["split"]
    ix=order[keep[order]]
    if not len(ix):
        return groups,np.zeros(len(groups),bool),0,0
    key,start,n=np.unique(data["pair"][ix],return_index=True,return_counts=True)
    a,b=np.divmod(key,len(size))
    area=np.sqrt(size[a]*size[b])
    strength=np.add.reduceat(weight[ix],start)/area
    required=np.where(low[ix[start]],rule.density,.25)
    candidates=np.flatnonzero(n>=required*area)
    i=candidates[np.lexsort((b[candidates],a[candidates],-strength[candidates]))]
    roots,changed,pairs=unite(a[i],b[i],size,mask,False,None,None,rule.cap)
    return roots[groups],changed[groups],pairs,int(np.count_nonzero(roots!=np.arange(len(size))))
