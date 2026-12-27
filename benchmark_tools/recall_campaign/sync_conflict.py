"""R618. A synchronized map can itself expose rival copy assignments."""
import os
import sys

import numpy as np
from numba import njit

import sync_reach as reach
from common import REC, digest, timed, write
from report import table

ti = reach.ti


@njit(cache=True)
def matrix(sp, keys):
    n = len(sp)
    slots = np.full((n, int(sp.max())+1), -1, np.int32)
    for key in keys:
        x, y = divmod(key, n)
        if x<0 or x>=y or sp[x]==sp[y]:
            raise ValueError("Not a cross-species pair")
        if slots[x, sp[y]]!=-1 or slots[y, sp[x]]!=-1:
            raise ValueError("Conflicting input slots")
        slots[x, sp[y]], slots[y, sp[x]] = y, x
    return slots


@njit(cache=True)
def witnesses(g, pairs, slots):
    common = np.zeros(len(pairs), np.int32)
    clash = np.zeros(len(pairs), np.int32)
    for i in range(len(pairs)):
        x, y = divmod(pairs[i],len(g))
        for s in range(slots.shape[1]):
            a, b = slots[x,s], slots[y,s]
            if a>=0 and b>=0:
                common[i] += a==b
                clash[i] += g[a]!=g[b]
    return common, clash


@njit(cache=True)
def cast(g, sp, slots, u, v):
    """Number of gene matches to taxa across each proposed union, both ways."""
    m, k = int(g.max())+1, slots.shape[1]
    present = np.zeros((m,k), np.bool_)
    count = np.zeros((m,k), np.int32)
    for x in range(len(g)):
        present[g[x], sp[x]] = True
        for s in range(k):
            count[g[x],s] += slots[x,s]>=0
    totals = np.zeros(len(u), np.int64)
    for i in range(len(u)):
        a,b = u[i],v[i]
        for s in range(k):
            if present[b,s]:
                totals[i] += count[a,s]
            if present[a,s]:
                totals[i] += count[b,s]
    return totals


def incidence(g, keys):
    x,y = np.divmod(keys,len(g))
    a,b = g[x],g[y]
    return np.unique(np.minimum(a,b).astype(np.int64)*len(g)+np.maximum(a,b),return_counts=True)


def find(keys, unique, n):
    out = np.zeros(len(keys),np.int64)
    if len(unique):
        pos = np.minimum(np.searchsorted(unique,keys),len(unique)-1)
        valid = unique[pos]==keys
        out[valid] = n[pos[valid]]
    return out


def anchor_input(sp, g, keys):
    return matrix(sp,keys),incidence(g,keys)


def conflict(sp, src, obs, reference):
    """Compress all gene-level decisions once per eligible whole-source contact."""
    g, size = src["g"], src["size"]
    sel, code = reach.eligibility(src, obs)
    key, start, count = np.unique(code,return_index=True,return_counts=True)
    u,v = np.divmod(key,len(g))
    keys = obs["keys"][sel]
    total = np.add.reduceat(obs["support"][sel].astype(np.int64)+obs["anchored"][sel],start)
    density = total/np.sqrt(size[u].astype(np.float64)*size[v])
    best = reach.reciprocal(u,v,density,len(size))
    initial, raw = reference
    current = matrix(sp,obs["keys"])
    inside_start = find(key,*raw)
    opposed = cast(g,sp,current,u,v)-2*count
    outside = cast(g,sp,initial,u,v)-2*inside_start
    if np.any(opposed<0) or np.any(outside<0):
        raise ValueError("Inconsistent directed slot counts")
    direct, original = witnesses(g,keys,initial)
    current_match, clash = witnesses(g,keys,current)
    if not np.array_equal(direct,obs["original"][sel]):
        raise ValueError("Mismatch with first map")
    def pool(seq):
        return np.add.reduceat(seq,start,dtype=np.int64)
    return dict(x=u.astype(np.int32),y=v.astype(np.int32),count=count,votes=total,best=best,
                current_out=opposed,initial_out=outside,initial_in=inside_start,
                current_clash=pool(clash),initial_clash=pool(original),initial_common=pool(direct),
                current_common=pool(current_match),new=pool(~obs["anchored"][sel]),
                single=(src["high"][u]==1)&(src["high"][v]==1))


def guards(a):
    slot = (a["current_out"]==0)&(a["initial_out"]==0)
    clean = slot & (a["current_clash"]==0) & (a["initial_clash"]==0)
    return dict(slot=slot,clean=clean,single=clean&a["single"],supported=clean&(a["initial_common"]>0))


def run(ds,dest):
    ti.validate()
    clock, census = {}, []
    dest.mkdir()
    with timed(clock,"inputs"):
        d = ti.Dataset(ds)
        info,_ = reach.setup(d)
        pins = {mode:digest(REC/f"results/R135-{ds}/{mode}.npz") for mode in info}
    base = {}
    for label,obs,ticket in reach.layers(ds):
        for mode,(src,_,_) in info.items():
            name = mode+"_"+label
            with timed(clock,name):
                if label.endswith("0"):
                    base[mode] = anchor_input(d.sp,src["g"],obs["keys"])
                data = conflict(d.sp,src,obs,base[mode])
                owner = reach.matched(len(src["size"]),data["x"][data["best"]],data["y"][data["best"]])
                check,full,_,_ = reach.propose(src,obs)
                if (not np.array_equal(owner,check) or
                    not np.array_equal(data["x"].astype(np.int64)*d.n+data["y"],full)):
                    raise ValueError("Full R617 mismatch")
                for key,mask in dict(all=np.ones(len(full),bool),**guards(data)).items():
                    census.append(dict(mode=mode,layer=label,guard=key,proposals=int(mask.sum()),
                        reciprocal=int(data["best"][mask].sum()),matches=int(data["count"][mask].sum()),
                        novel=int(data["new"][mask].sum())))
                np.savez_compressed(dest/(name+".npz"),**data)
    table(dest/"census.tsv",census)
    ti.validate()
    write(dest/"verified.json",dict(dataset=ds,clock=clock,job=os.environ["SLURM_JOB_ID"],
        code=digest(__file__),program=digest(reach.__file__),parent=ticket,pins=pins,
        files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
