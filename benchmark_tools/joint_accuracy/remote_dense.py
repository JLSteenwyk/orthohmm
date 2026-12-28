"""J013. Selective completion of native evidence in bounded family contexts."""
import numpy as np
from numba import njit

import ancestry_features as features
import ancestry_scopes as scopes
import ancestry_trees as trees
import witness_graph as graph
import witness_features as witness
import remote_screen as search


DIRECT = ("max_raw_fraction","min_raw_fraction","self_relative","rank_primary_min",
          "rank_primary_max","rescored_max_gap","missing_directions")
ADDITIONS = tuple("filled_"+k for k in features.CONTRAST[:-1])+DIRECT
FIELDS = {mode:prefix+ADDITIONS for mode,prefix in features.FIELDS.items()}
SETS = {mode:dict(sparse=len(features.FIELDS[mode]),augmented=len(cols))
        for mode,cols in FIELDS.items()}


def requests(labels,ok):
    """Compact unordered interactions including same-taxon alternatives, no diagonal."""
    n = len(labels)
    parts = []
    for v,row in enumerate(scopes.members(labels)):
        if not ok[v]:
            continue
        if len(row)>graph.LIMIT:
            raise ValueError("Oversized alternative")
        i,j = np.triu_indices(len(row),1)
        parts.append(row[i].astype(np.int64)*n+row[j])
    return np.sort(np.concatenate(parts)) if parts else np.empty(0,np.int64)


@njit(cache=True)
def lookup(h,keys):
    result = np.empty(len(keys))
    n = len(h.species)
    for k in range(len(keys)):
        result[k] = graph.score(h,keys[k]//n,keys[k]%n)
    return result


def union(h,hits):
    accepted = hits.significant
    if not accepted.any():
        return h
    n = len(h.species)
    new_q,new_t = divmod(hits.pairs[accepted],n)
    q = np.repeat(np.arange(n,dtype=np.int32),np.diff(h.start))
    return graph.graph(h.species,np.r_[q,new_q.astype(np.int32)],
               np.r_[h.target,new_t.astype(np.int32)],np.r_[h.value,hits.scaled[accepted]])


def complete(h,db,labels,ok,threads):
    n = len(labels)
    codes = requests(labels,ok)
    directed = search.both_directions(codes,n)
    found = lookup(h,directed)
    missing = found==0
    extra = search.score(db,h.species,directed[missing],threads)
    full = found.copy()
    full[missing] = extra.scaled
    filled = union(h,extra)
    # Preserve stored positive scores, and never treat subthreshold hits
    # as new witnesses in another species.
    expected = found.copy()
    expected[missing] = np.where(extra.significant,extra.scaled,0.)
    if not np.array_equal(lookup(filled,directed),expected):
        raise ValueError("Selective search disagrees with the augmented graph")
    return filled,directed,full,extra


def relative(h,full,x,y,xy,yx):
    zero = np.zeros(len(x))
    product = h.diag[x]*h.diag[y]
    seen = (product>0)&(xy>0)&(yx>0)
    ratio = np.full(len(x),-1.)
    ratio[seen] = np.minimum(1.,np.sqrt(xy[seen]*yx[seen]/product[seen]))
    rank,delta = [],[]
    for a,b,v in ((x,y,xy),(y,x,yx)):
        prior = h.top[a,h.species[b]]
        revised = full.top[a,h.species[b]]
        rank.append(np.minimum(3.,np.divide(v,prior,out=zero.copy(),where=prior>0)))
        delta.append(revised-prior)
    n = len(h.species)
    new = (lookup(h,x.astype(np.int64)*n+y)==0).astype(int)
    new+=lookup(h,y.astype(np.int64)*n+x)==0
    return np.column_stack((np.maximum(xy,yx),np.minimum(xy,yx),ratio,
                np.minimum(*rank),np.maximum(*rank),np.maximum(*delta),new)).astype(np.float32)


def augment(obs,full,directed,values,x,y,background):
    h,g = obs.graph,obs.group
    n = len(g)
    f,r = x.astype(np.int64)*n+y,y.astype(np.int64)*n+x
    i,j = np.searchsorted(directed,f),np.searchsorted(directed,r)
    if not np.array_equal(f,directed[i]) or not np.array_equal(r,directed[j]):
        raise ValueError("Missing selective scores")
    return np.column_stack((witness.features(full,background,g,x,y),
                         features.triplets(full,background,g,x,y)[:,:-1],
                         relative(h,full,x,y,values[i],values[j])))


def compute(root,mode,obs,scoped,threads):
    db = search.database(root/"input",obs.names)
    h,g = obs.graph,obs.group
    labels,valid = scoped.wide,scoped.wide_ok
    pairs = scoped.pairs(h.species)
    x,y = pairs.x,pairs.y
    if mode=="phy":
        from ancestry_extract import prior_calls
        original = prior_calls(root,obs,x,y)
        guide = trees.guide(root,obs)
        events = trees.read_events(root,obs,set(obs.source[valid[labels]]))
        saved = dict(left=guide.left,right=guide.right)
    else:
        original = g[x]==g[y]
        guide = events = None
        saved = {}
    first = features.gather(mode,obs,witness.anchors(h,g),x,y,original,guide,events)
    full,keys,values,added = complete(h,db,labels,valid,threads)
    anchors = witness.anchors(full,g)
    more = augment(obs,full,keys,values,x,y,anchors)
    if not np.array_equal(more,augment(obs,full,keys,values,y,x,anchors)):
        raise ValueError("Augmented results depend on observation order")
    z = np.column_stack((first,more))
    if not np.isfinite(z).all() or z.shape!=(len(x),len(FIELDS[mode])):
        raise ValueError("Invalid evidence")
    values_out = dict(group=g,source=obs.source,sp=h.species,x=x,y=y,called=original,z=z,
               additional=added.pairs,raw=added.raw,significant=added.significant,
               **vars(scoped),**saved)
    return values_out,dict(interactions=len(x),directed=len(keys),additional=len(added.pairs),
           retained=int(added.significant.sum()),primary=len(h.value),genes=len(g),groups=len(set(g)))
