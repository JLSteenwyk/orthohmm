"""R627. Single-contact products conditional on a binary species guide."""
import os
import sys
from typing import NamedTuple

import numpy as np
from numba import njit

import closure_verify as verification
from common import REC, digest, timed, write
from report import table
import sync_reach

cl = verification.model


class Layout(NamedTuple):
    sp: np.ndarray
    lca: np.ndarray
    atom: np.ndarray
    offset: np.ndarray
    genes: np.ndarray
    rank: np.ndarray
    index: np.ndarray
    height: np.ndarray


@njit(cache=True)
def heights(n,atom,rank,index,tree,node):
    # Pairwise connection time in postorder; vertices in the same clade
    # connect there iff their path height is no larger than the clade root.
    h = np.full(index[-1],-1,np.int32)
    owner = np.arange(n,dtype=np.int32)
    tail = owner.copy()
    nxt = np.full(n,-1,np.int32)
    for i in range(len(node)):
        x,y = divmod(tree[i],n)
        a,b = owner[x],owner[y]
        if a==b or atom[x]!=atom[y]:
            raise ValueError("Invalid component tree")
        u = a
        while u >= 0:
            v = b
            while v >= 0:
                h[index[u]+rank[v]] = h[index[v]+rank[u]] = node[i]
                v = nxt[v]
            u = nxt[u]
        v = b
        while v>=0:
            owner[v] = a
            v = nxt[v]
        nxt[tail[a]] = b
        tail[a] = tail[b]
    return h


def layout(sp,guide,forest):
    atom,tree,node = (forest[k] for k in ("atoms","tree","node"))
    n = len(sp)
    if (len(atom)!=n or np.any(atom<0) or np.any(atom>=n) or np.any(atom[atom]!=atom)
            or len(tree)!=len(node) or np.any(np.diff(node)<0)
            or np.any(tree//n>=tree%n) or np.any(tree<0)
            or not np.array_equal(node,guide[sp[tree//n],sp[tree%n]])):
        raise ValueError("Unrecognized single-link basis")
    size = np.bincount(atom,minlength=n)
    offset = np.r_[0,size.cumsum()]
    genes = np.argsort(atom,kind="stable").astype(np.int32)
    rank = np.empty(n,np.int32)
    rank[genes] = np.arange(n)-offset[atom[genes]]
    index = np.r_[0,size[atom].cumsum()]
    if index[-1]>200_000_000:
        raise ValueError("Need bounded component batches")
    height = heights(n,atom,rank,index,tree,node)
    if np.count_nonzero(height==-1)!=n:
        raise ValueError("Missing paths")
    return Layout(sp,guide,atom,offset,genes,rank,index,height)


@njit(cache=True)
def implied(model,x,y,u,v):
    node = model.lca[model.sp[u],model.sp[v]]
    return (model.sp[u]!=model.sp[v] and
            model.height[model.index[x]+model.rank[u]]<=node and
            model.height[model.index[y]+model.rank[v]]<=node)


@njit(cache=True)
def impact(model,x,y,start,emit,limit):
    n = len(x)
    count = np.zeros(len(start),np.int64)
    extra = np.empty(limit,np.int64)
    m = len(model.sp)
    used = 0
    for block in range(len(start)):
        i = start[block]
        last = start[block+1] if block+1<len(start) else n
        a,b = x[i],y[i]
        covers = True
        for j in range(i+1,last):
            if not implied(model,a,b,x[j],y[j]):
                covers = False
                break
        if not covers:
            continue
        u,v = model.atom[a],model.atom[b]
        for p in range(model.offset[u],model.offset[u+1]):
            f = model.genes[p]
            for q in range(model.offset[v],model.offset[v+1]):
                g = model.genes[q]
                if implied(model,a,b,f,g):
                    if emit:
                        if used>=limit:
                            raise ValueError("Wrong product length")
                        extra[used] = np.int64(min(f,g))*m+max(f,g)
                        used += 1
                    count[block] += 1
        if count[block]<last-i:
            raise ValueError("Product misses an asserted contact")
    if emit and used!=limit:
        raise ValueError("Missing required edge")
    return count,extra


def proposals(model,dirty,keys):
    n = len(model.sp)
    x,y = np.divmod(keys,n)
    if (np.any(x<0) or np.any(x>=y) or np.any(np.diff(keys)<=0)
            or np.any(model.sp[x]==model.sp[y])):
        raise ValueError("Not ordered cross-species contacts")
    a,b = model.atom[x],model.atom[y]
    swapped = a>b
    keep = (a!=b) & ~dirty[x] & ~dirty[y]
    q = np.where(swapped,y,x)[keep].astype(np.int32)
    t = np.where(swapped,x,y)[keep].astype(np.int32)
    pair = model.atom[q].astype(np.int64)*n + model.atom[t]
    labels = model.lca[model.sp[q],model.sp[t]]
    order = np.lexsort((t,q,labels,pair))
    q,t = q[order],t[order]
    code,starts,cnt = np.unique(pair[order],return_index=True,return_counts=True)
    size = np.diff(model.offset)
    product = size[code//n]*size[code%n]
    required,_ = impact(model,q,t,starts,False,0)
    ok = required>0
    if np.any((required<cnt)&ok) or np.any(required>product):
        raise ValueError("Out-of-range forced product")
    records = dict(x=q[starts[ok]],y=t[starts[ok]],votes=cnt[ok],implied=required[ok])
    summary = dict(links=len(keys),different=int((a!=b).sum()),clean=int(keep.sum()),
          component_pairs=len(code),coherent=int(ok.sum()),requested=int(cnt[ok].sum()),
          additional=int(required.sum()),full_product=int(product[ok].sum()),
          largest=int(required.max(initial=0)),trivial=int((required[ok]==cnt[ok]).sum()))
    return records,summary


def expand(model,candidates):
    size = int(np.sum(candidates["implied"]))
    if size>60_000_000:
        raise ValueError("Separate into smaller batches")
    x,y = candidates["x"],candidates["y"]
    if (np.any(model.atom[x]>=model.atom[y]) or len(x)!=len(y)
            or np.any(model.sp[x]==model.sp[y])):
        raise ValueError("Not directed across components")
    counts,keys = impact(model,x,y,np.arange(len(x)),True,size)
    if not np.array_equal(counts,candidates["implied"]):
        raise ValueError("Changed product sizes")
    return keys


def maps(ds):
    selected = None
    for name,obs,receipt in sync_reach.layers(ds):
        if name=="unique0":
            yield "base",obs["keys"],receipt
        if name=="unique2":
            yield "iter",obs["keys"],receipt
        if name.endswith(("1","2")):
            if selected is None:
                selected = obs["keys"]
            else:
                selected = selected[cl.contains(obs["keys"],selected)]
    yield "stable",selected,receipt


def setup(d):
    _,check = verification.prior("R626",d.name)
    forest,proof = verification.layer(d)
    m = layout(d.sp,cl.mapping(d),forest)
    return m,forest["affected"],dict(closure=proof,validation=check)


def run(ds,dest):
    cl.validate()
    clock,stats = {},[]
    dest.mkdir()
    with timed(clock,"components"):
        d = cl.Input(ds)
        m,dirty,stamps = setup(d)
    for name,keys,stamp in maps(ds):
        stamps["maps"] = stamp
        with timed(clock,name):
            plan,counts = proposals(m,dirty,keys)
            print(name,counts,flush=True)
            stats.append(dict(layer=name,**counts))
            np.savez_compressed(dest/f"{name}.npz",**plan)
    table(dest/"costs.tsv",stats)
    cl.validate()
    write(dest/"verified.json",dict(dataset=ds,clock=clock,job=os.environ["SLURM_JOB_ID"],
            code=digest(__file__),parents=stamps,files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
