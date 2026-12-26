"""R555. Label-blind capacity-limited trees of calibrated HMM neighbors."""
import os
import sys

import numpy as np
from numba import njit

import context_tree as ct
import global_flow as flow
from common import REC, digest, read, timed, write
from report import table

CAPS = (200,1000)
METHODS = ("genes","maximum","relative")


def contract(old,active,intact,cap):
    n = len(old)
    first = np.full(n,n,np.int64)
    np.minimum.at(first,old,np.arange(n))
    ok = active & intact
    if np.any(~ok[first[old[ok]]]) or not ct.scope.gc.stable(ok.astype(np.int32),old).all():
        raise ValueError("Partial source marked intact")
    # A source larger than the tree budget can provide context but
    # cannot be admitted as an intact source after segmentation.
    ok &= np.bincount(old)[old]<=cap
    return np.where(ok,first[old],np.arange(n))


def by_max(key,value):
    order = np.argsort(key,kind="stable")
    keys = key[order]
    start = np.flatnonzero(np.r_[True,keys[1:]!=keys[:-1]]) if len(keys) else np.empty(0,np.int64)
    return keys[start],np.maximum.reduceat(value[order],start)


def relative(unit,x,y,weight):
    """Min of directional mean strengths, including every uncovered member as zero."""
    n = len(unit)
    if not len(weight):
        return np.empty(0,np.int64),np.empty(0,float)
    top = np.zeros(n,float)
    np.maximum.at(top,x,weight)
    np.maximum.at(top,y,weight)
    # Pick one hit per gene to each OTHER unit before reducing by source.
    link = np.concatenate([x.astype(np.int64)*n+unit[y],y.astype(np.int64)*n+unit[x]])
    observed,peak = by_max(link,np.tile(weight,2))
    gene,target = np.divmod(observed,n)
    source = unit[gene]
    forward = source.astype(np.int64)*n+target
    if np.any(source == target) or not np.all(top[gene]>0):
        raise ValueError("Internal or nonpositive edge")
    codes,idx = np.unique(forward,return_inverse=True)
    row,col = np.divmod(codes,n)
    means = np.bincount(idx,weights=peak/top[gene],minlength=len(codes))/np.bincount(unit)[row]
    use = row<col
    reverse = col[use]*n+row[use]
    mate = np.searchsorted(codes,reverse)
    if (len(codes)!=2*len(mate) or np.any(mate>=len(codes))
            or not np.array_equal(codes[mate],reverse) or
            not np.all((means>0) & (means<=1+1e-12))):
        raise ValueError("Missing direction or unbounded relative support")
    return codes[use],np.minimum(means[use],means[mate])


@njit(cache=True)
def grow(unit,order,edge,cap):
    n = len(unit)
    count = np.bincount(unit,minlength=n)
    parent = np.arange(n)
    for i in order:
        x,y = edge[i]//n,edge[i]%n
        while parent[x] != x:
            x = parent[x]
        while parent[y] != y:
            y = parent[y]
        if x == y or count[x]+count[y]>cap:
            continue
        a,b = min(x,y),max(x,y)
        count[a] += count[b]
        parent[b] = a
    for i in range(len(parent)):
        parent[i] = parent[parent[i]]
    return parent[unit]


def forest(mode,cap,unit,graph):
    n = len(unit)
    if (mode not in METHODS or cap<=0 or not np.array_equal(unit[unit],unit)
            or np.bincount(unit).max()>cap):
        raise ValueError("Invalid initial units")
    x,y,w = graph
    keep = unit[x]!=unit[y]
    x,y,w = x[keep],y[keep],w[keep]
    a,b = unit[x].astype(np.int64),unit[y].astype(np.int64)
    if mode=="relative":
        edge,strength = relative(unit,x,y,w)
    else:
        edge,strength = by_max(np.minimum(a,b)*n+np.maximum(a,b),w)
    order = np.lexsort((edge,-strength))
    blocks = grow(unit,order,edge,cap)
    if np.any(blocks!=blocks[unit]) or np.bincount(blocks).max()>cap:
        raise ValueError("Over-budget or split source")
    return np.unique(blocks,return_inverse=True)[1].astype(np.int32),len(edge)


def describe(d,blocks,old,active,lengths,cap):
    state = ct.scope.strata(blocks,old,d.sp,d.pre,d.can,lengths)
    use = state["regime"]>0
    if (np.any((~active) & use[blocks]) or np.any(state["size"][use]>cap)
            or not ct.scope.gc.stable(active.astype(np.int32),blocks).all()):
        raise ValueError("Context outside giant or over budget")
    return dict(state,block=blocks)


def inputs(d):
    ctx,previous,proof = ct.load_roster(d)
    tr = REC/f"results/R003-{d.name}/trace.npz"
    if read(tr.parent/"verified.json")["trace"] != digest(tr):
        raise ValueError("Lengths changed")
    return ctx,previous,proof,np.load(tr)["lengths"]


def run(ds,dest):
    ct.ft.validate()
    dest.mkdir()
    clock = {}
    with timed(clock,"data"):
        d = ct.scope.ContextInput(ds)
        ctx,previous,proof,lengths = inputs(d)
        active = ctx["regime"][ctx["block"]]==3
        old = previous["groups"]
        data,_,network = flow.edges(ds,"conditional")
        x,y,w = flow.verify_graph(data,d.n)
        use = active[x] & (ctx["block"][x]==ctx["block"][y])
        graph = x[use],y[use],w[use]
        del x,y,w,data
    census = []
    for cap in CAPS:
        units = contract(old,active,ctx["intact"],cap)
        for mode in METHODS:
            code = mode+str(cap)
            with timed(clock,code):
                unit = np.arange(d.n) if mode=="genes" else units
                blocks,edges = forest(mode,cap,unit,graph)
                if not ct.scope.gc.stable(ctx["block"],blocks).all():
                    raise ValueError("Mixed parent contexts")
                state = describe(d,blocks,old,active,lengths,cap)
                mask = state["regime"]>0
                assigned = mask[blocks]
                row = dict(arm=code,cap=cap,mode=mode,original=int(active.sum()),
                    edges=len(graph[0]),units=len(np.unique(unit[active])),between=edges,
                    groups=len(np.unique(blocks[active])),contexts=int(mask.sum()),
                    pilot=int(state["pilot"].sum()),genes=int(assigned.sum()),
                    eligible=int((assigned & state["intact"]).sum()),
                    full_sources=int(state["intact_roots"][mask].sum()),
                    largest=int(state["size"][mask].max(initial=0)),work=int(state["work"][mask].sum()))
                print(code,row["contexts"],row["genes"],flush=True)
                census.append(row)
                np.savez_compressed(dest/(code+".npz"),block=blocks)
    table(dest/"census.tsv",census)
    write(dest/"verified.json",dict(dataset=ds,job=os.environ["SLURM_JOB_ID"],clock=clock,
          code=digest(__file__),source=proof,network=network,
          files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
