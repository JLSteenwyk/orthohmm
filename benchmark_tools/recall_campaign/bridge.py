"""Join complementary incomplete groups from direct HMM evidence. No reference access."""
from dataclasses import dataclass

import numpy as np
from numba import njit

from scope import composition
from core_repair import top_hits


def leaders(groups, sp, hits, select=None):
    if select is None:
        select = np.arange(len(groups), dtype=np.int32)
    local = np.full(len(sp),-1,np.int32)
    local[select] = np.arange(len(select),dtype=np.int32)
    first, second, winner = top_hits(*hits,sp,local,select,int(sp.max())+1)
    return first, second, winner, select, local


@njit(cache=True)
def candidates(groups, sp, masks, primary, second, winner, select, local):
    pairs = []
    for i in range(len(select)):
        a = select[i]
        left, sa = groups[a], sp[a]
        for sb in range(winner.shape[1]):
            b = winner[i,sb]
            if b < 0 or sb == sa:
                continue
            j = local[b]
            right = groups[b]
            if j < 0 or right == left:
                continue
            overlap = False
            for k in range(masks.shape[1]):
                if masks[left,k] & masks[right,k]:
                    overlap = True
                    break
            if overlap:
                continue
            reverse = winner[j,sa]
            if reverse >= 0 and (reverse != a or b < a):
                continue
            w = primary[i,sb]
            level = w
            gap = 1.-second[i,sb]/w
            copy = 1.-max(primary[i,sa],primary[j,sb])/w
            if reverse == a:
                v = primary[j,sa]
                gap = min(gap,1.-second[j,sa]/v)
                copy = 1.-max(primary[i,sa]/w,primary[j,sb]/v)
                level = min(w,v)
            pairs.append((a, b, int(reverse == a), level, gap, copy))
    data = np.empty((len(pairs),6),np.float64)
    for k in range(len(pairs)):
        a,b,r,s,g,c = pairs[k]
        data[k,0],data[k,1],data[k,2],data[k,3],data[k,4],data[k,5]=a,b,r,s,g,c
    return data


def direct(groups, pre, sp, hits, *, allow_multiple=False):
    size, _, copies, masks = composition(groups,sp)
    indices = (np.arange(len(groups),dtype=np.int32) if allow_multiple
               else np.flatnonzero(copies[groups]==1).astype(np.int32))
    first, second, winner, select, local = leaders(groups,sp,hits,indices)
    data = candidates(groups,sp,masks,first,second,winner,select,local)
    del first, second, winner
    x,y = data[:,:2].T.astype(np.int32)
    u,v = groups[x],groups[y]
    key = np.minimum(u,v).astype(np.int64)*len(size)+np.maximum(u,v)
    count = np.bincount(pre)
    split = (size[groups]==1)&(count[pre]>1)
    return dict(pair=key, x=x, y=y, reciprocal=data[:,2].astype(bool),
                score=data[:,3], gap=data[:,4], copy=data[:,5],
                split=split[x]|split[y], same=pre[x]==pre[y])


@dataclass(frozen=True)
class Join:
    name: str
    reciprocal: bool = True
    gap: float = 0.
    copy: float = -np.inf
    floor: float = 0.
    support: int = 1
    density: float = 0.
    only_pair: bool = False
    avoid_split: bool = True
    not_both_single: bool = False
    mutual_groups: bool = False


def settings():
    yield Join("all",reciprocal=False,avoid_split=False)
    yield Join("all_mutual",avoid_split=False)
    for reciprocal in (True,False):
        label = "rbh" if reciprocal else "either"
        yield Join(label,reciprocal)
        yield Join(label+"_two",reciprocal,support=2)
        yield Join(label+"_pair",reciprocal,only_pair=True)
        yield Join(label+"_best",reciprocal,mutual_groups=True)
        yield Join(label+"_copy",reciprocal,copy=0.)
        yield Join(label+"_margin",reciprocal,gap=.15,copy=0.)
        yield Join(label+"_multi",reciprocal,gap=.15,copy=0.,not_both_single=True)
        yield Join(label+"_dense",reciprocal,gap=.10,copy=0.,density=.25)
        yield Join(label+"_strict",reciprocal,gap=.15,copy=0.,floor=1.,mutual_groups=True)
        yield Join(label+"_strict2",reciprocal,gap=.15,copy=0.,floor=1.,support=2)


def group_support(size, data, rule):
    maximum = len(size)
    keep = (data["gap"] >= rule.gap) & (data["copy"] >= rule.copy) & (data["score"]>=rule.floor)
    if rule.avoid_split:
        keep &= ~data["split"]
    if rule.reciprocal:
        keep &= data["reciprocal"]
    weight = data["score"] * (1.+data["gap"]) * (1.+data["reciprocal"])
    ix = np.flatnonzero(keep)
    ix = ix[np.argsort(data["pair"][ix],kind="stable")]
    keys, start, cnt = np.unique(data["pair"][ix],return_index=True,return_counts=True)
    a,b = np.divmod(keys,maximum)
    w = np.add.reduceat(weight[ix], start)
    coverage = cnt/(size[a]*size[b])
    strength = w/np.sqrt(size[a]*size[b])
    ok = (cnt>=rule.support)&(coverage>=rule.density)
    if rule.not_both_single:
        ok &= np.maximum(size[a],size[b])>1
    if rule.mutual_groups:
        best = np.zeros(maximum)
        np.maximum.at(best,a,strength)
        np.maximum.at(best,b,strength)
        ok &= (best[a]==strength) & (best[b]==strength)
    ix = np.flatnonzero(ok)
    ix = ix[np.lexsort((b[ix],a[ix],-strength[ix]))]
    return a[ix], b[ix], strength[ix]


@njit(cache=True)
def unite(a,b,size,masks,single,locations=None,lca=None,max_size=0):
    roots = np.arange(len(size),dtype=np.int32)
    changed = np.zeros(len(size),np.bool_)
    sizes = size.copy()
    space = masks.copy()
    pairs = 0
    for i in range(len(a)):
        x,y = a[i],b[i]
        while roots[x]!=x:
            x = roots[x]
        while roots[y]!=y:
            y = roots[y]
        if x==y or (single and (changed[x] or changed[y])):
            continue
        if max_size>0 and sizes[x]+sizes[y]>max_size:
            continue
        if locations is not None and lca is not None:
            parent = lca[locations[x],locations[y]]
            if parent==locations[x] or parent==locations[y]:
                continue
        skip = False
        for k in range(space.shape[1]):
            if space[x,k]&space[y,k]:
                skip = True
                break
        if skip:
            continue
        if sizes[x]<sizes[y] or (sizes[x]==sizes[y] and y<x):
            x,y = y,x
        if locations is not None and lca is not None:
            locations[x] = lca[locations[x],locations[y]]
        for k in range(space.shape[1]):
            space[x,k] |= space[y,k]
        pairs += sizes[x]*sizes[y]
        sizes[x] += sizes[y]
        roots[y] = x
        changed[x] = changed[y] = True
    for i in range(len(roots)):
        while roots[i] != roots[roots[i]]:
            roots[i] = roots[roots[i]]
    return roots, changed, pairs


def merge(groups, masks, size, data, rule):
    a,b,_ = group_support(size, data, rule)
    roots, changed, pairs = unite(a,b,size,masks,rule.only_pair)
    return roots[groups], changed[groups], pairs, int(np.sum(roots!=np.arange(len(roots))))
