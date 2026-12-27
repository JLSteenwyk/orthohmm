"""R584. Evidence for recent same-taxon duplication in proposed disjoint unions.

A maximin path is tested by connecting the threshold graph, not computing
all pairs of paths. Scores here are HMM affinities, not a calibrated clock.
"""
from itertools import product
import os
import sys

import numpy as np
from numba import njit

import screen_prior as screen
from common import HERE, REC, digest, read, timed, write
from panel import rows
from report import table

ti = screen.ti
METHODS = ("full", "drop", "both")
STYLES = ("all", "single") + tuple(".".join(v) for v in product(
          ("local","source"), ("taxon","path"), ("either","mutual"), ("any","covered")))


def adjacent(g, owner, batches):
    """CSR of all significant directed hits confined to affected components."""
    u = owner[g]
    active = np.bincount(owner, minlength=len(owner))>1
    parts = []
    for x,y,w in batches:
        if not len(x)==len(y)==len(w):
            raise ValueError("Incomplete hit batch")
        for i in range(0, len(x), 2**20):
            a,b,z = x[i:i+2**20], y[i:i+2**20], w[i:i+2**20]
            if min(a.min(),b.min())<0 or max(a.max(),b.max())>=len(g):
                raise ValueError("Gene outside universe")
            keep = (a!=b) & (u[a]==u[b]) & active[u[a]]
            if keep.any():
                parts.append((a[keep], b[keep], z[keep]))
    if not parts:
        return np.zeros(len(g)+1,np.int64), np.empty(0,np.int32), np.empty(0,np.float64)
    a,b,z = (np.concatenate(v) for v in zip(*parts, strict=True))
    if np.any(z<0) or not np.isfinite(z).all():
        raise ValueError("Nonphysical hit")
    order = np.argsort(a, kind="stable")
    start = np.zeros(len(g)+1, np.int64)
    np.cumsum(np.bincount(a,minlength=len(g)),out=start[1:])
    return start,b[order].astype(np.int32),z[order].astype(np.float64)


@njit(cache=True)
def _check(group, taxon, matrix):
    n = len(group)
    local = np.zeros(n)
    count = np.zeros(n, np.int32)
    single = True
    for i in range(n):
        for j in range(n):
            if taxon[i]==taxon[j]:
                if group[i]!=group[j]:
                    raise ValueError("Overlapping taxa")
                count[i]+=1
                if i!=j:
                    single = False
            if group[i]!=group[j]:
                local[i] = max(local[i],matrix[i,j],matrix[j,i])
    source = np.zeros(n)
    covered = True
    for i in range(n):
        observed = False
        for j in range(n):
            if group[i]==group[j]:
                source[i] = max(source[i],local[j])
                if taxon[i]==taxon[j] and local[j]>0:
                    observed = True
        if count[i]>1 and not observed:
            covered = False
    out = np.zeros(18, np.bool_)
    out[0] = True
    out[1] = single
    if source.min()<=0:
        return out
    if single:
        out[2:] = True
        return out
    for rule in range(8):
        threshold = source if rule&4 else local
        parent = np.arange(n, dtype=np.int32)
        for i in range(n):
            for j in range(i):
                if group[i]!=group[j] or (not rule&2 and taxon[i]!=taxon[j]):
                    continue
                a,b = matrix[i,j],matrix[j,i]
                strength = min(a,b) if rule&1 else max(a,b)
                if strength<=0 or strength<max(threshold[i],threshold[j]):
                    continue
                x,y = i,j
                while x!=parent[x]:
                    x = parent[x]
                while y!=parent[y]:
                    y = parent[y]
                parent[x] = y
        for i in range(n):
            x = i
            while x!=parent[x]:
                x = parent[x]
            parent[i] = x
        certified = True
        for i in range(n):
            for j in range(i):
                if taxon[i]==taxon[j] and parent[i]!=parent[j]:
                    certified = False
        out[2+rule*2] = certified
        out[3+rule*2] = certified and covered
    return out


@njit(cache=True)
def _certify(group,taxon,u,genes,offsets,roots,start,y,z):
    lookup = np.zeros(len(group),np.int32)
    result = np.zeros((len(roots),18),np.bool_)
    for k in range(len(roots)):
        root = roots[k]
        block = genes[offsets[root]:offsets[root+1]]
        if not 1<len(block)<=200:
            raise ValueError("Ineligible component size")
        for p in range(len(block)):
            lookup[block[p]] = p
        matrix = np.zeros((len(block),len(block)))
        for p in range(len(block)):
            a = block[p]
            for j in range(start[a],start[a+1]):
                if u[y[j]]==root:
                    q = lookup[y[j]]
                    matrix[p,q] = max(matrix[p,q],z[j])
        result[k,:] = _check(group[block],taxon[block],matrix)
    return result


def checks(g,sp,owner,csr):
    if (g.shape!=sp.shape or np.any(g<0) or np.max(g)>=len(owner)
            or np.any(owner<0) or np.any(owner>np.arange(len(owner)))
            or not np.array_equal(owner[owner],owner)):
        raise ValueError("Invalid owner")
    roots = np.flatnonzero(np.bincount(owner,minlength=len(owner))>1)
    u = owner[g]
    genes = np.argsort(u,kind="stable")
    offsets = np.zeros(len(owner)+1,np.int64)
    np.cumsum(np.bincount(u,minlength=len(owner)),out=offsets[1:])
    return roots, _certify(g,sp,u,genes,offsets,roots,*csr)


def decisions(g,sp,proposed,batches):
    if not proposed:
        return
    parent = next(iter(proposed.values()))
    csr = adjacent(g,parent,batches)
    for method,owner in proposed.items():
        if len(parent)!=len(owner) or np.any(parent[owner]!=parent):
            raise ValueError("Missing parent edges")
        roots, passed = checks(g,sp,owner,csr)
        yield method,owner,roots,passed


def apply(owner,roots,passed,style):
    take = np.zeros(len(owner),bool)
    take[roots] = passed[:,STYLES.index(style)]
    return np.where(take[owner],owner,np.arange(len(owner),dtype=owner.dtype))


def run(ds,dest):
    ti.validate()
    dest.mkdir()
    clock,summary,stamps = {},[],{}
    with timed(clock,"inputs"):
        d = ti.Dataset(ds)
        _,_,initial,targeted = screen.prior.source(d)
        root = REC/f"results/R576-{ds}/verified.json"
        parent, = (row for row in rows(HERE/"R576_jobs.tsv") if row["dataset"]==ds)
        if digest(root)!=parent["sha256"]:
            raise ValueError("Different input")
    for mode in ("seq","phy"):
        with timed(clock,mode):
            control,_,_,stamps[mode] = screen.load(d,mode)
            archive = ti.cache(d,"R576",mode+"_targeted")
            offered = {k:archive[k+".only"] for k in METHODS}
            for tag,owner,roots,passed in decisions(control,d.sp,offered,(initial,targeted)):
                np.savez_compressed(dest/(mode+"_"+tag+".npz"),owner=owner,roots=roots,passed=passed)
                for j,name in enumerate(STYLES):
                    accepted = passed[:,j]
                    summary.append(dict(mode=mode,arm=tag,style=name,offered=len(roots),
                            accepted=accepted.sum(),with_duplicate=(accepted&~passed[:,1]).sum()))
    table(dest/"census.tsv",summary)
    ti.validate()
    write(dest/"verified.json",dict(dataset=ds,job=os.environ["SLURM_JOB_ID"],
        clock=clock,code=digest(__file__),source=digest(root),stamps=stamps,
        files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
