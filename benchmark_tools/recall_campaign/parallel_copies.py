"""R022: a repeated species overlap is stronger when two independent reciprocal matches recur."""
from dataclasses import dataclass

import numpy as np
from numba import njit

from bridge import leaders
from partition import cuts


@njit(cache=True)
def repeated(left,right,active,sp,first,second,win,select,local):
    n=len(sp)
    width=win.shape[1]
    parent=np.full(n+len(left),-1,np.int32)
    for i in range(len(left)):
        parent[left[i]]=parent[right[i]]=n+i
    out=[]
    for i in range(len(select)):
        a=select[i]
        sa=sp[a]
        for sb in range(sa+1,width):
            b=win[i,sb]
            if b<0 or active[a]!=active[b]:
                continue
            j=local[b]
            if j<0 or win[j,sa]!=a:
                continue
            gap=1-max(second[i,sb]/first[i,sb],second[j,sa]/first[j,sa])
            x,y=a,b
            while x!=y and x>=0 and y>=0:
                if x<y:
                    x=parent[x]
                else:
                    y=parent[y]
            if x<n or x!=y:
                raise ValueError("Cross-family anchor")
            out.append(((x-n)*width*width + sa*width + sb,gap))
    keys=np.empty(len(out),np.int64)
    weight=np.empty(len(out),np.float64)
    for i in range(len(out)):
        keys[i],weight[i]=out[i]
    return keys,weight


def anchor_map(n,left,right,keys,width):
    nodes,position=np.divmod(np.unique(keys),width*width)
    idx=np.searchsorted(nodes,np.arange(len(left)+1))
    cache={}
    shared=np.zeros(len(left),np.int32)
    cross=np.zeros_like(shared)
    possible=np.zeros_like(shared)
    # Each bit denotes a taxon pair. The LCA assignment guarantees that
    # a recurring bit in two children represents two distinct gene pairs.
    for i,(a,b) in enumerate(zip(left,right)):
        x=cache.pop(int(a),0)
        y=cache.pop(int(b),0)
        inner=0
        for j in range(idx[i],idx[i+1]):
            inner|=1<<int(position[j])
        shared[i]=(x&y).bit_count()
        cross[i]=inner.bit_count()
        possible[i]=min(x.bit_count(),y.bit_count())
        cache[n+i]=x|y|inner
    return shared,cross,possible


def quantify(tree,sp,hits):
    active=tree["active"]
    select=np.flatnonzero((active>=0)&(active<tree["offset"])).astype(np.int32)
    a,b=tree["left"],tree["right"]
    data=leaders(active,sp,hits,select)
    keys,gaps=repeated(a,b,active,sp,*data)
    width=data[0].shape[1]
    del data
    out={}
    for suffix,level in (("unique",1e-10),("certain",.15)):
        shared,cross,possible=anchor_map(len(sp),a,b,keys[gaps>=level],width)
        out["shared_"+suffix]=shared
        out["cross_"+suffix]=cross
        out["possible_"+suffix]=possible
    return out


@dataclass(frozen=True)
class Paired:
    name:str
    threshold:int
    margin:str="unique"
    cross:float=.25
    fraction:float=0.
    burden:int=0
    root_only:bool=False
    preserve:bool=False


def cuts_for(tree,info,p):
    shared=info["shared_"+p.margin]
    cross=info["cross_unique"]
    possible=info["possible_"+p.margin]
    cut=((shared>=p.threshold)&(cross<=p.cross*shared)&
         (shared>=p.fraction*possible)&(tree["shared"]>=p.burden))
    return cut


@njit(cache=True)
def peel(n,left,right,flags):
    # A small coherent branch can be separated without isolating every
    # other leaf on the path to the root.
    label=np.arange(n+len(left),dtype=np.int32)
    count=np.ones(len(label),np.int32)
    for i in range(len(left)):
        count[n+i]=count[left[i]]+count[right[i]]
    for i in range(len(left)-1,-1,-1):
        x,y=left[i],right[i]
        if flags[i]:
            largest=x if count[x]>=count[y] else y
            label[largest]=label[n+i]
        else:
            label[x]=label[y]=label[n+i]
    return label[:n]


def apply_paired(base,tree,info,p):
    flag=cuts_for(tree,info,p)
    if p.preserve:
        out=peel(len(base),tree["left"],tree["right"],flag)
    else:
        out=cuts(len(base),tree["left"],tree["right"],flag,not p.root_only)
    active=tree["active"]
    return np.where((active>=0)&(active<tree["offset"]),len(base)+out,base)


def policies():
    for threshold in (3,6,10,15,28,45):
        for margin in ("unique","certain"):
            for mode,kwargs in (("all",{}),("no_cross",dict(cross=0.)),("root",dict(root_only=True)),
                                ("contained",dict(fraction=.6)),("peel",dict(preserve=True)),
                                ("peel_strict",dict(preserve=True,cross=0.,fraction=.6))):
                yield Paired(f"{threshold}_{margin}_{mode}",threshold,margin,**kwargs)
