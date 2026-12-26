"""R165. Optimistic bound allowing any compatible path in the proposal graph."""
import argparse
import os

import numpy as np
from numba import njit
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

from ceiling import admissible, bound, rec, root
from common import HERE, REC, digest, timed, write
from panel import rows
from reference import Dataset
from report import table
from scores import Outcome
from screen_bridge import get_hits
from screen_combine import cache
from screen_islands import controls
from screen_sparse import read_extra
from stages import checked


@njit(cache=True)
def compatible(src, dst, offsets, edges, size, masks, budget):
    # A valid union induces a simple path with disjoint species occupancy.
    # Stop if the search is expensive but count that path as possible.
    statuses = np.zeros(len(src), np.int32)
    stack = np.zeros(201, np.int32)
    cursor = np.zeros(201, np.int64)
    cost = np.zeros(201, np.int32)
    for k in range(len(src)):
        a, b = src[k], dst[k]
        if offsets[a+1]-offsets[a] > offsets[b+1]-offsets[b]:
            a, b = b, a
        if size[a] + size[b] > 200:
            continue
        unavailable = masks[a] | masks[b]
        valid = True
        for j in range(masks.shape[1]):
            if masks[a, j] & masks[b, j]:
                valid = False
        if not valid:
            continue
        i = 0
        stack[i], cursor[i], cost[i] = a, offsets[a], size[a]+size[b]
        scans = 0
        while i >= 0:
            v = stack[i]
            if cursor[i] == offsets[v+1]:
                if i > 0:
                    for j in range(masks.shape[1]):
                        unavailable[j] ^= masks[v,j]
                i -= 1
                continue
            scans += 1
            if scans > budget:
                statuses[k] = -1
                break
            w = edges[cursor[i]]
            cursor[i] += 1
            if w == b:
                statuses[k] = i + 1
                break
            if cost[i]+size[w] > 200:
                continue
            overlap = False
            for j in range(masks.shape[1]):
                if unavailable[j] & masks[w,j]:
                    overlap = True
                    break
            if overlap:
                continue
            for j in range(masks.shape[1]):
                unavailable[j] |= masks[w,j]
            cost[i+1] = cost[i]+size[w]
            i += 1
            stack[i], cursor[i] = w, offsets[w]
    return statuses


def graph(plan, g, intact, n):
    x, y = plan.links.left, plan.links.right
    keep = intact[x] & intact[y]
    a, b, _ = plan.copies
    u, v = np.r_[g[x[keep]], g[a]], np.r_[g[y[keep]], g[b]]
    m = coo_matrix((np.ones(len(u), bool), (u,v)), shape=(n,n)).tocsr()
    m = m.maximum(m.T).tocsr()
    m.sort_indices()
    return m, connected_components(m, directed=False)[1]


def run(dataset, dest):
    dest.mkdir(parents=True)
    clock = {}
    with timed(clock, "load"):
        d = Dataset(dataset)
        if d.sp.max() >= 200:
            raise ValueError("Assumes at most 200 distinct taxa for isolated-copy unions")
        pre, _, can, g, control = controls(d)
        k = cache(d,"R135","phy")
        alt = root(d, can, g, "equal") if d.name == "qfo" else None
        lengths = checked(REC/f"results/R003-{dataset}", "trace.npz", "trace")["lengths"]
        extra = read_extra(d,"R053")
        h = rec.evidence.leaders(d.sp, get_hits(d), tuple(extra[k] for k in ("x","y","score")))
        plan = rec.RecoveryPlan.prepare(d.sp, pre, can, lengths, h, phylogenetic=True)
        size, _, masks = rec.composition(g, d.sp)
        bsize = np.bincount(can)[can]
        intact = size[g] == bsize
        isolated = (bsize == 1) & (np.bincount(pre)[pre] > 1)
        adj, labels = graph(plan, g, intact, len(size))
    results = []
    budget = 200000
    for r, old in zip(d.refs, control["phy"]):
        with timed(clock, r.name):
            actual = Outcome(r,pairs=k["keys"]) if r.qfo else Outcome(r,groups=k["groups"])
            second = Outcome(r,pairs=alt) if r.qfo else old
            candidates = np.flatnonzero(r.positive & r.eligible & ~old.tp & ~second.tp)
            x, y = r.x[candidates], r.y[candidates]
            ok = admissible(x,y,g,intact,size,masks,isolated,pre) & (labels[g[x]] == labels[g[y]])
            proposed = np.zeros(len(r.x), bool)
            proposed[candidates[ok]] = True
            scope = "all_proposals"
            generous = bound(r, old, actual, second, g, proposed, None, "phy", scope)
            reference, = (z for z in rows(HERE/"R161_bounds.tsv") if z["mode"]=="phy" and
                          z["endpoint"]==r.name and z["scope"]==scope)
            if generous["upper_f1"] != float(reference["upper_f1"]):
                raise ValueError("Mismatch with connectivity bound")
            u, v = g[x[ok]], g[y[ok]]
            keys, back = np.unique(np.minimum(u,v).astype(np.int64)*len(size)+np.maximum(u,v),
                                   return_inverse=True)
            src, dst = np.divmod(keys,len(size))
            status = compatible(src, dst, adj.indptr, adj.indices, size, masks, budget)
            # Refuse to exclude a single observed positive as unreachable.
            possible = proposed.copy()
            possible[candidates[ok]] = status[back] != 0
            result = bound(r,old,actual,second,g,possible,None,"phy","compatible_path")
            unresolved = status[back] < 0
            result.update(connected_tp=int(ok.sum()),source_pairs=len(keys),
                          ruled_out=int((status[back] == 0).sum()),
                          unclassified=int(unresolved.sum()), visits_per_pair=budget,
                          loosened_bound_f1=generous["upper_f1"])
            results.append(result)
    table(dest/"paths.tsv",results)
    write(dest/"verified.json",dict(dataset=d.name,clock=clock,job=os.environ["SLURM_JOB_ID"],
        code=digest(__file__),files={"paths.tsv":digest(dest/"paths.tsv")}))


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("dataset")
    p.add_argument("run")
    args = p.parse_args()
    run(args.dataset, REC/f"results/{args.run}")
