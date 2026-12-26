"""R546. Native evidence only: merge supported roots, never take the closure as native."""
from itertools import product
import os
import sys
import time

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

import context_evidence as evidence
from common import REC, read, digest, write, timed
from reference import Dataset, contains
from root_capacity import sources
from screen_combine import cache
from screen_islands import controls
from screen_outgroup import score

gc = evidence.gc


def join(groups, a, b):
    """Union over active sources only; compact labels do not change the partition."""
    if len(a) != len(b) or np.any(a == b):
        raise ValueError("Not cross-family calls")
    if not len(a):
        return groups, 0
    active, inverse = np.unique(np.r_[a,b], return_inverse=True)
    graph = coo_matrix((np.ones(len(a), bool), (inverse[:len(a)], inverse[len(a):])),
                       shape=(len(active),len(active))).tocsr()
    n, label = connected_components(graph, directed=False)
    first = np.full(n, len(groups), groups.dtype)
    np.minimum.at(first, label, active)
    translate = np.arange(groups.max()+1, dtype=groups.dtype)
    translate[active] = first[label]
    return translate[groups], len(active)-n


def hit_count(a, b, leaders, n):
    offsets, target, score, runner = (leaders[k] for k in ("offset","target","score","runner"))
    if (len(offsets) != n+1 or offsets[0] or offsets[-1] != len(target)
            or len(target) != len(score) or len(score) != len(runner) or
            np.any(np.diff(offsets) < 0) or np.any(target < 0) or np.any(target >= n)
            or not np.isfinite(score).all() or not np.isfinite(runner).all()):
        raise ValueError("Unverified leadership")
    ok = (score > 0) & (runner <= .85*score)
    keys = np.flatnonzero(ok)
    query = np.searchsorted(offsets[1:], keys, side="right")
    support = np.sort(query.astype(np.int64)*n+target[keys])
    ab = contains(support, a.astype(np.int64)*n+b)
    ba = contains(support, b.astype(np.int64)*n+a)
    return ab.astype(np.int8)+ba.astype(np.int8)


def masks(ctx, state, g, leaders, nominees):
    keys = state["keys"]
    a, b = np.divmod(keys, len(g))
    x, y = g[a], g[b]
    if (np.any(np.diff(keys) <= 0) or np.any(a >= b) or np.any(x == y)
            or not (state["intact"][a] & state["intact"][b]).all()
            or np.any(state["roots"][a] != state["roots"][b])):
        raise ValueError("Bad candidate calls")
    protect = state["protected"][a] & state["protected"][b]
    size = ctx["regime"][ctx["block"][a]]
    if not np.isin(size, [1,2]).all() or np.any(ctx["block"][a] != ctx["block"][b]):
        raise ValueError("Wrong context stratum")
    complete = gc.stable(ctx["raw"], g)
    raw = complete[a] & complete[b] & (ctx["raw"][a] == ctx["raw"][b])
    hit = hit_count(a,b,leaders,len(g))
    pair = nominees["x"].astype(np.int64)*len(g) + nominees["y"]
    voted = contains(pair, np.minimum(x,y).astype(np.int64)*len(g)+np.maximum(x,y))
    all_calls = np.ones(len(a), bool)
    flags = state["tags"]
    masks = [dict(combined=all_calls, small=size==1, large=size==2),
             dict(intact=all_calls, protected=protect),
             dict(guarded=(flags&2)>0, agree=(flags&3)==3, high=flags==15),
             dict(joint=all_calls, raw=raw, one=hit>=1, both=hit==2,
                  raw_one=raw & (hit>=1), raw_both=raw & (hit==2), vote=voted)]
    return x,y,masks

def proposals(state, g, masks):
    x, y, selectors = masks
    for choices in product(*(s.items() for s in selectors)):
        wall, cpu = time.monotonic(), time.process_time()
        name = ".".join(k for k,v in choices)
        which = np.logical_and.reduce([v for k,v in choices])
        added = state["keys"][which]
        new, joins = join(g, x[which], y[which])
        cost = dict(wall_s=time.monotonic()-wall, cpu_s=time.process_time()-cpu)
        yield name, new, added, joins, cost


def run(ds, dest):
    evidence.ct.ft.validate()
    dest.mkdir()
    clock = {}
    with timed(clock, "inputs"):
        d = evidence.ct.scope.ContextInput(ds)
        ctx, old, roster = evidence.ct.load_roster(d)
        base = REC/f"results/R545-{ds}"
        v = read(base/"verified.json")
        if (v["code"] != digest(evidence.__file__) or v["roster"] != roster or
                v["dataset"] != ds or any(digest(base/k) != sha for k,sha in v["files"].items())
                or any(digest(REC/f"results/{k}-{ds}/verified.json") != sha for k,sha in v["trees"].items())):
            raise ValueError("Unknown tree evidence")
        state = cache(d, "R545", "state")
        prior, nominees, tag = sources(d)
        if any(not np.array_equal(old[k],prior[k]) for k in ("groups","keys")):
            raise ValueError("Different starting predictions")
    with timed(clock, "evidence"):
        leaders = cache(d, "R201", "prior")
        attributes = masks(ctx, state, old["groups"], leaders, nominees)
        del leaders
    with timed(clock, "assessment"):
        reference = Dataset(ds)
        if d.ids != reference.ids or not np.array_equal(d.sp, reference.sp):
            raise ValueError("Different gene assignments")
        control = controls(reference)[-1]["phy"]
        score(reference, dest, old, control, proposals(state, old["groups"], attributes))
    write(dest/"verified.json", dict(dataset=ds, job=os.environ["SLURM_JOB_ID"], clock=clock,
          code=digest(__file__), nomination=tag, roster=roster, source=digest(base/"verified.json"),
          leaders=digest(REC/f"results/R201-{ds}/prior.npz"),
          files={"scores.tsv":digest(dest/"scores.tsv")}))


if __name__ == "__main__":
    run(sys.argv[1], REC/"results"/sys.argv[2])
