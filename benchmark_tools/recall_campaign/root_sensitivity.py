"""Edge-root sensitivity under the production LCA score. No reference labels.

A pair's LCA for any root is either the artificial root across its
edge or one original node, oriented away from that root. Count once per
event, weighting it by the number of eligible placements on its stem side.
"""
from dataclasses import dataclass
from functools import lru_cache
from itertools import combinations

import numpy as np
from numba import njit


SETS = ("ties","near","dup","sum")


@dataclass(frozen=True)
class Side:
    leaves: tuple
    taxa: int
    mapping: int
    dup: int
    loss: int
    edges: int
    strict: bool
    disjoint: bool


def combine(parts, lca, depth):
    if len(parts) < 2:
        raise ValueError("Unary gene node")
    species = edges = 0
    overlap = False
    loc = parts[0].mapping
    for p in parts:
        overlap |= bool(species & p.taxa)
        species |= p.taxa
        edges |= p.edges
        loc = int(lca[loc,p.mapping])
    dup = overlap or any(loc == p.mapping for p in parts)
    cost = sum(p.loss+max(0,int(depth[p.mapping])-int(depth[loc])-int(not dup))
               for p in parts)
    return Side(tuple(i for p in parts for i in p.leaves),species,loc,
                sum(p.dup for p in parts)+int(dup),cost,edges,
                not dup and len(parts)==2,not overlap and len(parts)==2)


def eligible(costs):
    d,l = min(costs)
    t = min(a+b for a,b in costs)
    outcomes = [(x==d and y==l,x==d and y<=l+2,x==d,x+y<=t+1) for x,y in costs]
    return tuple(sum(1<<j for j,flag in enumerate(mask) if flag) for mask in zip(*outcomes))


@njit(cache=True)
def counts(n, offsets, sizes, genes, weights):
    z = np.zeros((n,n,weights.shape[1]),np.int32)
    for r in range(len(sizes)):
        start = offsets[r]
        mid = start+sizes[r]
        for i in range(start,mid):
            a = genes[i]
            for j in range(mid,offsets[r+1]):
                b = genes[j]
                for k in range(weights.shape[1]):
                    z[a,b,k] += weights[r,k]
    return z + z.transpose((1,0,2))


def score(tree, ids, sp, lca):
    """Return relative root counts, denominator and audit. Require a tested optimum."""
    index = {x:i for i,x in enumerate(tree.find_clades())}
    adj = [[] for x in index]
    taxa = {}
    for x,i in index.items():
        if x.is_terminal():
            taxa[i] = ids[x.name]
        for y in x.clades:
            j = index[y]
            adj[i].append(j)
            adj[j].append(i)
    if sorted(taxa.values()) != list(range(len(sp))) or len(sp)<2:
        raise ValueError("Inconsistent local gene indices")
    seed = index[tree.root]
    retained = None
    if len(adj[seed])==2:
        a,b = adj[seed]
        adj[a].remove(seed)
        adj[b].remove(seed)
        adj[a].append(b)
        adj[b].append(a)
        adj[seed] = []
        retained = tuple(sorted((a,b)))
    edges = [(x,y) for x,kids in enumerate(adj) for y in kids if x < y]
    bits = {pair:1<<i for i,pair in enumerate(edges)}
    depth = (lca==np.arange(len(lca))[None,:]).sum(axis=1)-1

    def bit(x,y):
        return bits[(x,y) if x<y else (y,x)]

    @lru_cache(None)
    def side(u,v):
        if u in taxa:
            k = taxa[u]
            t = int(sp[k])
            return Side((k,),1<<t,t,0,0,0,False,False)
        kids = [w for w in adj[u] if w!=v]
        obj = combine([side(w,u) for w in kids],lca,depth)
        return Side(obj.leaves,obj.taxa,obj.mapping,obj.dup,obj.loss,
                    obj.edges | sum(bit(u,w) for w in kids),obj.strict,obj.disjoint)

    top = [combine([side(x,y),side(y,x)],lca,depth) for x,y in edges]
    costs = [(x.dup,x.loss) for x in top]
    masks = eligible(costs)
    if retained is not None and not (masks[0] & bits[retained]):
        raise ValueError(("Saved root not optimal",costs[edges.index(retained)],min(costs)))
    denom = np.asarray([m.bit_count() for m in masks],np.int32)
    rows, sizes, weights = [], [], []
    def add(where, parts, state):
        selected = [int((m & where).bit_count()) for m in masks]
        if not any(selected):
            return
        for x,y in combinations(parts,2):
            rows.append(x.leaves+y.leaves)
            sizes.append(len(x.leaves))
            weights.append(selected + [v*state.strict for v in selected]
                           + [v*state.disjoint for v in selected])

    for (a,b),state in zip(edges,top):
        add(bit(a,b),[side(a,b),side(b,a)],state)
        for x,y in ((a,b),(b,a)):
            if x in taxa:
                continue
            children = [side(w,x) for w in adj[x] if w!=y]
            add(bit(x,y)|side(y,x).edges, children, side(x,y))
    side.cache_clear()
    offsets = np.cumsum([0]+[len(r) for r in rows])
    genes = np.fromiter((i for r in rows for i in r),dtype=np.int32)
    z = counts(len(sp),offsets,np.asarray(sizes),genes,np.asarray(weights,dtype=np.int32))
    k = len(SETS)
    # All unordered pairs, including within-species negatives, must be counted once per placement.
    if (not np.all(z[np.triu_indices(len(sp),k=1)][:,:k]==denom)
            or np.any(z[:, :, k:2*k]>z[:, :, 2*k:]) or np.any(z[:, :, 2*k:]>denom)):
        raise ValueError("Inconsistent root marginalization")
    audit = dict(tested=len(edges),dup=min(costs)[0],loss=min(costs)[1],root_ok=retained is not None,
                 **{k+"_n":int(v) for k,v in zip(SETS,denom)})
    return z[:,:,k:],denom,audit
