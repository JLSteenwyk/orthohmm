"""R023: near-duplicate support and reciprocal evidence for ambiguous gene-tree events."""
import numpy as np
from numba import njit

from bridge import leaders
from conflicts import ordered_by_query


@njit(cache=True)
def to_partner(ind,col,val,x,y):
    for k in range(ind[x],ind[x+1]):
        if col[k]==y:
            return val[k]
    return 0.


@njit(cache=True)
def ev(keys,native,sp,first,second,win,ind,col,val):
    n=len(sp)
    k=len(keys)
    common=np.zeros((k,2),np.bool_)
    same=np.zeros((k,2),np.float64)
    level=np.zeros((k,2),np.float64)
    strong=np.zeros((k,2),np.bool_)
    direct=np.zeros((k,2),np.float64)
    best=np.zeros((k,2),np.float64)
    relative=np.zeros((k,2),np.float64)
    reciprocal=np.zeros(k,np.bool_)
    margin=np.zeros(k,np.float64)
    for i in range(k):
        x,y=keys[i]//n,keys[i]%n
        a,b=sp[x],sp[y]
        if win[x,b]==y and win[y,a]==x:
            reciprocal[i]=True
            margin[i]=1-max(second[x,b]/first[x,b],second[y,a]/first[y,a])
        for j in range(2):
            p,q,u,v=(x,y,a,b) if j==0 else (y,x,b,a)
            direct[i,j]=to_partner(ind,col,val,p,q)
            best[i,j]=first[p,v]
            z=win[p,u]
            if z<0:
                continue
            same[i,j]=first[p,u]
            k0=min(q,z)*n+max(q,z)
            w=np.searchsorted(native,k0)
            if w==len(native) or native[w]!=k0:
                continue
            common[i,j]=True
            strong[i,j]=win[z,u]==p
            level[i,j]=max(to_partner(ind,col,val,z,q),to_partner(ind,col,val,q,z))
            relative[i,j]=max(first[p,v],first[z,v],first[q,u],level[i,j])
    return common,same,level,strong,direct,best,relative,reciprocal,margin


def prepare_features(keys,native,sp,hits):
    f,s,w,_,_=leaders(sp,sp,hits)
    ind,col,val=ordered_by_query(*hits,len(sp))
    rows=ev(keys,native,sp,f,s,w,ind,col,val)
    return dict(zip(("common","same","level","strong","direct","best","relative","reciprocal","margin"),rows))


def variants(data,low):
    either=data["direct"].max(axis=1)
    vote=data["common"]
    rb=data["reciprocal"]
    gap=data["margin"]
    yield "relax",low
    for name,lim in (("weak",low),("all",np.ones(len(rb),bool))):
        yield name+"_mutual",lim&rb
        yield name+"_best",lim&((data["direct"]==data["best"])&(data["direct"]>0)).any(axis=1)
        for sep in (.05,.15,.3):
            keep=lim&rb&(gap>=sep)
            stem=name+"_reciprocal_"+str(sep)
            yield stem,keep
            yield stem+"_nocopy",keep&(data["direct"]>=data["same"]).all(axis=1)
        for m in (0.,1.,1.2):
            signal=vote&(data["same"]>m*data["relative"])
            base=name+"_copy_"+str(m)
            yield base,lim&signal.any(axis=1)
            yield base+"_symmetric",lim&(signal&data["strong"]).any(axis=1)
            yield base+"_direct",lim&signal.any(axis=1)&(either>0.)
            yield base+"_close",lim&(signal&(data["level"]>0)&
                (either[:,None]>=.8*data["level"])).any(axis=1)
