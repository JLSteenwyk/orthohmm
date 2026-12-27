"""R635. Store nested connectivity, never the quadratic implied relation."""
import os
import sys
from typing import NamedTuple

import numpy as np
from numba import njit

import tree_offers as t
from common import REC,digest,read,timed,write
from report import table
import sparse_hierarchy as sh

f,ti = t.f,t.ti
NAMES = ("control","base","iter","stable",*t.NAMES,"peak","balanced")


class Index(NamedTuple):
    order: np.ndarray
    rank: np.ndarray
    span: np.ndarray
    offset: np.ndarray


def indexing(sp,lca):
    num = int(sp.max())+1
    guide = f.cl.check_guide(lca,num)
    if num<2 or np.any(np.bincount(sp)==0):
        raise ValueError("Missing taxon")
    tips = {v:[v] for v in range(num)}
    for node,(a,b) in guide:
        tips[node] = tips[a]+tips[b]
    index = np.argsort(tips[len(lca)-1])
    order = np.argsort(index[sp],kind="stable").astype(np.int32)
    rank = np.empty_like(order)
    rank[order] = np.arange(len(order))
    starts = np.r_[0,np.bincount(index[sp]).cumsum()]
    span = np.array([(starts[index[tips[a][0]]],starts[index[tips[b][0]]],
                      starts[index[tips[b][-1]]+1]) for _,(a,b) in guide],np.int64)
    offset = np.r_[0,np.cumsum(span[:,2]-span[:,0])]
    if np.any(np.diff(span,axis=1)<=0) or offset[-1]>200_000_000:
        raise ValueError("Unsafe storage")
    return Index(order,rank,span,offset)


@njit(cache=True)
def root(par,x):
    while par[x]!=x:
        par[x] = par[par[x]]
        x = par[x]
    return x


@njit(cache=True)
def assign(ix,edges,bounds):
    n = len(ix.order)
    parent = np.arange(n,dtype=np.int32)
    size = np.ones(n,np.int32)
    smallest = parent.copy()
    labels = np.empty(ix.offset[-1],np.int32)
    cross = np.zeros(len(ix.span),np.int64)
    tally = np.zeros(n,np.int64)
    for s in range(len(ix.span)):
        lo,mid,hi = ix.span[s]
        for j in range(bounds[s],bounds[s+1]):
            x,y = divmod(edges[j],n)
            a,b = root(parent,x),root(parent,y)
            if a!=b:
                if size[a]<size[b]:
                    a,b = b,a
                parent[b] = a
                smallest[a] = min(smallest[a],smallest[b])
                size[a] += size[b]
        start = ix.offset[s]-lo
        for i in range(lo,hi):
            label = smallest[root(parent,ix.order[i])]
            labels[start+i] = label
            if i<mid:
                tally[label] += 1
            else:
                cross[s] += tally[label]
        for i in range(lo,mid):
            tally[labels[start+i]] = 0
    return labels,cross


def available(ix,labels,sp,lca,x,y):
    row = lca[sp[x],sp[y]]-len(ix.span)-1
    if np.any(row<0):
        raise ValueError("Within-species query")
    start = ix.offset[row]-ix.span[row,0]
    return labels[start+ix.rank[x]]==labels[start+ix.rank[y]]


def represent(ix,sp,lca,assertions):
    n = len(sp)
    x,y = np.divmod(assertions,n)
    if np.any(x<0) or np.any(x>=y) or np.any(sp[x]==sp[y]):
        raise ValueError("Expected cross-species links")
    b = lca[sp[x],sp[y]]-len(ix.span)-1
    bounds = np.r_[0,np.bincount(b,minlength=len(ix.span)).cumsum()]
    out,count = assign(ix,assertions[np.argsort(b,kind="stable")],bounds)
    if not available(ix,out,sp,lca,x,y).all():
        raise ValueError("Missing original contact")
    return out,count


def nominations(d,stamps):
    yield "control",np.empty(0,np.int64)
    for name,keys,ticket in f.maps(d.name):
        stamps["maps"] = ticket
        yield name,keys
    contexts,stamps["trees"] = t.s.sources(d)
    for name,data in zip(t.NAMES,t.candidates(d.sp,contexts),strict=True):
        yield name,data
    folder,stamps["relay"] = t.s.prior("R605b",d.name)
    meta = read(folder/"verified.json")
    if meta["sparse"]!=digest(sh.__file__) or meta["channel"]!="relay":
        raise ValueError("Unverified relay contacts")
    for method in ("peak","balanced"):
        keys,_ = sh.pairs(ti.cache(d,"R605b",method))
        yield method,keys


def state(d):
    _,audit = t.s.prior("R626",d.name)
    base,receipt = f.verification.layer(d)
    native = ti.cache(d,"R135","phy")
    dirty = base["affected"]
    keys = native["keys"]
    good = keys[~dirty[keys//d.n]]
    tree = base["tree"]
    skeleton = tree[~dirty[tree//d.n]]
    atom = base["atoms"]
    lca = f.cl.mapping(d)
    ix = indexing(d.sp,lca)
    if (not np.array_equal(dirty[atom],dirty) or not np.array_equal(native["groups"][atom],native["groups"])
            or np.any(dirty[good%d.n]) or np.any(dirty[skeleton%d.n])):
        raise ValueError("Not isolated baseline components")
    return ix,lca,atom,dirty,native,good,skeleton,dict(basis=receipt,independent=audit)


def eligible(keys,n,dirty,atom):
    x,y = np.divmod(keys,n)
    if np.any(np.diff(keys)<=0) or np.any(x<0) or np.any(x>=y):
        raise ValueError("Invalid assertion set")
    return keys[~dirty[x]&~dirty[y]&(atom[x]!=atom[y])]


def run(ds,dest):
    ti.validate()
    clock,census = {},[]
    dest.mkdir()
    with timed(clock,"index"):
        d = f.cl.Input(ds)
        ix,lca,atom,dirty,old,good,tree,stamps = state(d)
        np.savez_compressed(dest/"index.npz",**ix._asdict())
    for name,raw in nominations(d,stamps):
        with timed(clock,name):
            added = eligible(raw,d.n,dirty,atom)
            labels,cross = represent(ix,d.sp,lca,np.r_[tree,added])
            x,y = np.divmod(good,d.n)
            if not available(ix,labels,d.sp,lca,x,y).all():
                raise ValueError("Missing backbone")
            if name=="control" and cross.sum()!=len(good):
                raise ValueError("Incorrect control")
            if cross.sum()<len(good)+len(added):
                raise ValueError("Insufficient coverage")
            top = labels[ix.offset[-2]:]
            stats = dict(layer=name,inputs=len(raw),retained=len(added),vertices=d.n,
                old_clean=len(good),all_prior=len(old["keys"]),blocks=len(np.unique(top)),
                largest=int(np.bincount(top).max()),implied=int(cross.sum()-len(good)),
                slots=len(labels))
            census.append(stats)
            print(stats,flush=True)
            np.savez_compressed(dest/f"{name}.npz",labels=labels,cross=cross)
    if tuple(z["layer"] for z in census)!=NAMES:
        raise ValueError("Missing proposal graph")
    table(dest/"census.tsv",census)
    ti.validate()
    write(dest/"verified.json",dict(dataset=ds,job=os.environ["SLURM_JOB_ID"],
        code=digest(__file__),inputs=stamps,clock=clock,
        files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
