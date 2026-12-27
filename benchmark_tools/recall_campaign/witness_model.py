"""R949. Require both a donor relationship and a reciprocal hit before compatibility tests."""
from collections import Counter

import numpy as np
from numba import njit

import donor_pruning as pruning
from path_quartets import _witnesses


LOCK = "3ecc55f4ef758831285ba302f2871098daac6c3417422ef3b4b084425e838c2b"
SOURCES = ("direct","clear","one","quartet")
RULES = SOURCES + tuple("pruned_"+s for s in SOURCES)


def restore(sp,links):
    n = len(sp)
    if not n or sp.ndim!=1 or sp.dtype.kind not in "iu" or int(sp.max())>=n:
        raise ValueError("Bad species labels")
    x,y = np.divmod(links,n)
    if (links.dtype!=np.int64 or links.ndim!=1 or np.any(x<0) or np.any(x>=y) or
            np.any(links[1:]<=links[:-1]) or np.any(sp[x]==sp[y]) or np.any(sp<0)):
        raise ValueError("Bad reciprocal set")
    top = np.full((n,int(sp.max())+1),-1,np.int32)
    top[x,sp[y]] = y
    top[y,sp[x]] = x
    if np.any(top[x,sp[y]]!=y) or np.any(top[y,sp[x]]!=x):
        raise ValueError("Nonunique reciprocal partners")
    return top


@njit
def signals(pairs,sp,top,dist):
    out = np.zeros((len(pairs),4),np.int32)
    for i in range(len(pairs)):
        x,y = divmod(pairs[i],len(sp))
        if top[x,sp[y]]!=y or top[y,sp[x]]!=x:
            raise ValueError("Missing reciprocal hit")
        out[i,:] = _witnesses(x,y,sp,top,dist)
    return out


def screens(info):
    if info.ndim!=2 or info.shape[1]!=4 or np.any(info<0):
        raise ValueError("Bad evidence shape")
    agree,conflict,sites,level = info.T
    if (np.any(sites>agree) or np.any(level>2) or np.any((level>0)&(agree<2))
            or np.any((level==2)&(sites<2))):
        raise ValueError("Inconsistent witnesses")
    return (np.ones(len(info),bool),conflict==0,(conflict==0)&(agree>0),(conflict==0)&(level==2))


def reduce_sets(a,sp,lca,contacts,info):
    masks = dict(zip(SOURCES,screens(info),strict=True))
    if len(contacts)!=len(info):
        raise ValueError("No observations")
    sets = {k:contacts[v] for k,v in masks.items()}
    keep = {k:np.zeros(len(contacts),bool) for k in SOURCES}
    counts = {k:Counter() for k in SOURCES}
    checked = largest = 0
    for genes,old,index,new in pruning.blocks(a,contacts):
        checked += len(index)
        largest = max(largest,len(genes))
        local = sp[genes].tolist()
        graph = pruning.adjacency(len(genes),old.tolist())
        eligible = pruning.masks(local,lca)
        pairs = new.tolist()
        for key,take in masks.items():
            left,history = pruning.prune(graph,local,pairs,np.flatnonzero(take[index]),eligible)
            keep[key][index[left]] = True
            for step,losses in enumerate(history,1):
                for reason,n in losses.items():
                    counts[key][step,reason]+=n
    if checked!=len(contacts):
        raise ValueError("Not all proposals visited")
    log = []
    for key,changes in counts.items():
        label = "pruned_"+key
        before = len(sets[key])
        sets[label] = contacts[keep[key]]
        for step in range(1,2+max((s for s,_ in changes),default=0)):
            path,triple,both = (changes[step,r] for r in (1,2,3))
            before -= path+triple+both
            log.append(dict(rule=label,step=step,path=path,triple=triple,both=both,remaining=before))
        if before!=len(sets[label]) or np.any(keep[key]&~masks[key]):
            raise ValueError("Not a subset")
    return sets,log,largest
