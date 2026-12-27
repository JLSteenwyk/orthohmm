"""R617. How much do synchronized contacts offer without transitive joins?"""
import os
import sys

import numpy as np
import species_sync as sync
from common import HERE, REC, digest, read, timed, write
from relay_capacity import prior
from panel import rows
from report import table

ti, pi = sync.prior.ti, sync.prior.pi


def sources(sp, g, previous, candidates):
    size, richness, high, mask = ti.composition(g, sp)
    whole = ti.at_source(g, previous) & ti.at_source(g, candidates)
    if (size == 0).any() or len(sp)!=len(g):
        raise ValueError("Not a compact partition")
    return dict(size=size, richness=richness, high=high, mask=mask, whole=whole, g=g)


def eligibility(src, obs):
    n = len(src["g"])
    keys = obs["keys"]
    x, y = np.divmod(keys, n)
    a, b = src["g"][x], src["g"][y]
    ok, mask = src["whole"], src["mask"]
    possible = np.flatnonzero(ok[a] & ok[b] & (a!=b))
    indices = possible[~np.any(mask[a[possible]] & mask[b[possible]], axis=1)]
    code = np.minimum(a[indices], b[indices]).astype(np.int64)*n + np.maximum(a[indices], b[indices])
    order = np.argsort(code, kind="stable")
    return indices[order], code[order]


def reciprocal(u, v, weight, m):
    if np.any(u>=v) or not np.all(np.isfinite(weight)) or np.any(weight<=0):
        raise ValueError("Invalid competing hypotheses")
    top = np.zeros(m, np.float64)
    np.maximum.at(top, u, weight)
    np.maximum.at(top, v, weight)
    best_u, best_v = weight==top[u], weight==top[v]
    counts = np.bincount(u[best_u],minlength=m)+np.bincount(v[best_v],minlength=m)
    return best_u & best_v & (counts[u] == 1) & (counts[v] == 1)


def matched(m, u, v):
    if len(np.unique(np.r_[u,v])) != 2*len(u):
        raise ValueError("Non-disjoint hypotheses")
    owner = np.arange(m, dtype=np.int32)
    owner[v] = u
    return owner


def propose(src, obs):
    size = src["size"]
    sel, code = eligibility(src, obs)
    contact, start = np.unique(code,return_index=True)
    u, v = np.divmod(contact,len(src["g"]))
    votes = obs["support"][sel].astype(np.int64)+obs["anchored"][sel]
    total = np.add.reduceat(votes,start)
    density = total/np.sqrt(size[u].astype(np.float64)*size[v])
    keep = reciprocal(u,v,density,len(size))
    new = np.logical_or.reduceat(~obs["anchored"][sel],start)
    return matched(len(size),u[keep],v[keep]),contact,contact[new],len(sel)


def layers(ds):
    path, ticket = prior("R616",ds)
    proof = read(path/"verified.json")
    if (proof["code"] != digest(sync.__file__) or proof["source"] != digest(sync.prior.__file__) or
         proof["inputs"]["secondary"] != digest(REC/f"results/R053-{ds}/verified.json")):
        raise ValueError("Unverified R616")
    for level in sync.FLOORS:
        for cycle in range(3):
            with np.load(path/f"{level}{cycle}.npz") as f:
                yield level+str(cycle), dict(f), ticket


def setup(d):
    _, seq, can, phy, baseline = ti.controls(d)
    expected = {(r["mode"],r["endpoint"]):r for r in rows(HERE/"R135_scores.tsv")}
    out = {}
    for mode, previous, candidates in (("seq",seq,seq), ("phy",phy,can)):
        old = ti.cache(d, "R135", mode)
        g = ti.compact(old["groups"])
        src = sources(d.sp,g,previous,candidates)
        current = pi.evaluation(d,mode,g,old)
        for r,obs in zip(d.refs,current,strict=True):
            ref = expected[mode,r.name]
            if any(obs.summary[k]!=float(ref[k]) for k in ("precision","recall","f1","tp","fp","fn")):
                raise ValueError("Unrecognized production score")
        out[mode] = (src,old,current)
    return out,baseline


def reach(d, ref, before, g, contact):
    x, y = g[ref.x], g[ref.y]
    keys = np.minimum(x,y).astype(np.int64)*d.n + np.maximum(x,y)
    return ti.ceiling(ref,before,ti.contains(contact,keys))


def run(ds, dest):
    ti.validate()
    clock, scores, gains = {}, [], []
    dest.mkdir()
    with timed(clock,"inputs"):
        d = ti.Dataset(ds)
        inputs, baseline = setup(d)
    for label, obs, ticket in layers(ds):
        with timed(clock,label):
            for mode,(src,old,current) in inputs.items():
                owner, full, new, n = propose(src,obs)
                g = src["g"]
                variants = list(pi.metrics(d,mode,g,owner,old,current,baseline))
                for r,base,score in zip(d.refs,current,variants,strict=True):
                    if score["endpoint"]!=r.name:
                        raise ValueError("Unmatched endpoints")
                    row = dict(experiment=label,mode=mode,endpoint=r.name)
                    scores.append(dict(experiment=label,**score))
                    for scope,links in (("all",full),("new",new)):
                        best = reach(d,r,base,g,links)
                        if scope=="all" and best["available"]<score["vs_selected_added_tp"]:
                            raise ValueError("Projection exceeds capacity")
                        gains.append(dict(**row,scope=scope,matched=n,contacts=len(links),**best))
    if len(scores)!=12*len(d.refs):
        raise ValueError("Missing arm")
    table(dest/"scores.tsv",scores)
    table(dest/"capacity.tsv",gains)
    ti.validate()
    write(dest/"verified.json",dict(dataset=ds,job=os.environ["SLURM_JOB_ID"],clock=clock,
            code=digest(__file__),parent=ticket,metric=digest(pi.__file__),
            files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1], REC/"results"/sys.argv[2])
