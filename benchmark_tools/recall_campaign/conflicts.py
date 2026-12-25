"""R014: flag pair assignments contradicted by stronger matches in the same target species."""
from dataclasses import dataclass

import numpy as np
from numba import njit

from bridge import leaders


@njit(cache=True)
def ordered_by_query(q, t, w, n):
    ind = np.zeros(n+1,np.int64)
    for a in q:
        ind[a+1]+=1
    ind=np.cumsum(ind)
    where=ind[:-1].copy()
    col=np.empty(len(t),np.int32)
    val=np.empty(len(w),np.float64)
    for i in range(len(q)):
        j=where[q[i]]
        col[j]=t[i]
        val[j]=w[i]
        where[q[i]]+=1
    return ind,col,val


@njit(cache=True)
def evidence(keys, group, sp, first, second, winner, ind, col, val):
    n=len(group)
    nkeys=len(keys)
    weight=np.zeros((nkeys,2))
    margin=np.zeros((nkeys,2))
    alt=np.zeros((nkeys,2))
    reciprocal=np.zeros((nkeys,2),np.bool_)
    inside=np.zeros((nkeys,2),np.bool_)
    original=np.zeros((nkeys,2),np.float64)
    replacement=np.full((nkeys,2),-1,np.int32)
    for i in range(nkeys):
        a=keys[i]//n
        b=keys[i]%n
        for j in range(2):
            x,y = (a,b) if j==0 else (b,a)
            tax=sp[y]
            z=winner[x,tax]
            if z==y:
                original[i,j]=first[x,tax]
                continue
            if z<0:
                continue
            direct=0.
            for u in range(ind[x],ind[x+1]):
                if col[u]==y:
                    direct=val[u]
                    break
            original[i,j]=direct
            replacement[i,j]=z
            w=first[x,tax]
            alt[i,j]=w
            weight[i,j]=1-direct/w
            margin[i,j]=1-second[x,tax]/w
            reciprocal[i,j]=winner[z,sp[x]]==x
            inside[i,j]=group[x]==group[z]
    return weight,margin,alt,reciprocal,inside,original,replacement


def discordance(keys, groups, sp, hits):
    first,second,winner,_,_=leaders(groups,sp,hits)
    ind,col,val=ordered_by_query(*hits,len(groups))
    result=evidence(keys,groups,sp,first,second,winner,ind,col,val)
    return dict(zip(("excess","gap","alt","rbh","inside","score","replacement"),result))


@dataclass(frozen=True)
class Veto:
    name:str
    side:int=2
    margin:float=.1
    excess:float=.25
    floor:float=1.
    rbh:int=0
    outside:int=0
    measured:bool=False
    uncertain:bool=False


def options():
    for p,m in ((.1,.05),(.25,.1),(.5,.2)):
        for rule in ("both","both_rbh","rbh","outside","direct","uncertain","one","one_uncertain"):
            yield Veto(f"{rule}_{int(p*100)}",side=1 if rule.startswith("one") else 2,margin=m,
                excess=p,rbh=2 if rule=="both_rbh" else int(rule=="rbh" or rule.startswith("one")),
                outside=int(rule=="outside"),measured=rule=="direct",uncertain="uncertain" in rule)


def flagged(data,low,rule):
    stronger=(data["excess"]>=rule.excess)&(data["gap"]>=rule.margin)&(data["alt"]>=rule.floor)
    if rule.measured:
        stronger&=(data["score"]>0)
    keep=(stronger[:,0]&stronger[:,1]) if rule.side==2 else (stronger[:,0]|stronger[:,1])
    if rule.rbh:
        rb=stronger&data["rbh"]
        keep&=(rb[:,0]&rb[:,1]) if rule.rbh==2 else (rb[:,0]|rb[:,1])
    if rule.outside:
        extra=stronger&~data["inside"]
        keep&=extra[:,0]|extra[:,1]
    if rule.uncertain:
        keep&=low
    return keep
