"""J006. Label-free deterministic cuts and reciprocal disjoint joins."""
from dataclasses import dataclass
from itertools import product
import math

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components


CUT = (0.,.2,.5,.8,.95)
JOIN = (0.,.9,.98,.995)


@dataclass
class Decision:
    cut: float
    join: float
    groups: np.ndarray
    splits: np.ndarray
    edges: np.ndarray
    added: np.ndarray


def check(scores,n):
    if (scores.shape!=(n,) or not np.isfinite(scores).all() or
            np.any(scores<0.) or np.any(scores>1.)):
        raise ValueError("Invalid same-founder scores")


def split(d,p,cut):
    """Atoms are nodes. Each comparison meeting the cutoff supplies a link."""
    g,t,a = d.group,d.tasks,d.atom
    n = g.max()+1
    if not cut:
        return g.copy(),np.zeros(n,np.bool_)
    if a.min()<0 or a.max()>=len(a):
        raise ValueError("Invalid atom identifier")
    at = np.full(len(a),-1,np.int32)
    at[a] = g
    if (at[a]!=g).any():
        raise ValueError("An atom crosses a boundary")
    u,v = a[t.x],a[t.y]
    within = (u!=v)&(g[t.x]==g[t.y])
    touched = np.zeros(len(a),np.bool_)
    touched[u[within]] = True
    touched[v[within]] = True
    protected = np.zeros(n,np.bool_)
    protected[g[~touched[a]]] = True
    ok = within&(p>=cut)
    links = csr_matrix((np.ones(int(ok.sum()),np.bool_),(u[ok],v[ok])),shape=(len(a),len(a)))
    _,parts = connected_components(links,directed=False)
    sub = parts[a]
    first = np.empty(n,np.int32)
    first[g] = sub
    broken = np.zeros(n,np.bool_)
    broken[g[sub!=first[g]]] = True
    broken[protected] = False
    return np.where(broken[g],n+sub,g),broken


def join_scores(t,p):
    keys = np.flatnonzero(t.left!=t.right)
    # fsum removes the effect of ordering a cross-product of nearly tied scores.
    means = np.zeros(len(t.left),np.float64)
    for k in keys:
        i,j = t.start[k:k+2]
        means[k] = math.fsum(p[i:j])/(j-i)
    return means


def reciprocal(t,means,blocked,join):
    if not join:
        return np.empty(0,np.int64)
    eligible = (t.left!=t.right)&~blocked[t.left]&~blocked[t.right]&(means>=join)
    choice = np.full(len(blocked),-1,np.int64)
    top = np.full(len(blocked),-1.)
    for i in np.flatnonzero(eligible):
        for g in (t.left[i],t.right[i]):
            if means[i]>top[g]:
                top[g] = means[i]
                choice[g] = i
            elif means[i]==top[g]:
                choice[g] = -1
    ids = np.arange(len(means))
    return np.flatnonzero(eligible&(choice[t.left]==ids)&(choice[t.right]==ids))


def project(d,p,policies=None):
    check(p,len(d.tasks.x))
    t = d.tasks
    n = d.group.max()+1
    means = join_scores(t,p)
    if policies is None:
        policies = tuple(product(CUT,JOIN))
    cached = {}
    for cut,join in policies:
        if not 0.<=cut<=1. or not 0.<=join<=1.:
            raise ValueError("Invalid cutoff")
        if cut not in cached:
            cached[cut] = split(d,p,cut)
        groups,blocked = cached[cut]
        edges = reciprocal(t,means,blocked,join)
        result = groups.copy()
        if edges.size:
            merge = np.arange(n,dtype=np.int32)
            merge[t.right[edges]] = t.left[edges]
            fixed = ~blocked[d.group]
            result[fixed] = merge[d.group[fixed]]
            added = np.concatenate([np.arange(t.start[i],t.start[i+1]) for i in edges])
        else:
            added = np.empty(0,np.int64)
        yield Decision(cut,join,result,np.flatnonzero(blocked),edges,added)
