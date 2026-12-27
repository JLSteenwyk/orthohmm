"""R640. Connectivity after every single optional-edge or endpoint dropout."""
import os
import sys

import numpy as np
from numba import njit

import closure_meet as m
from common import REC,digest,read,timed,write
from report import table

c,ti = m.c,m.ti
LEVELS = ("edge","gene")


@njit(cache=True)
def adjacent(head,dst,prev,pos,u,v):
    dst[pos] = v
    prev[pos] = head[u]
    head[u] = pos
    dst[pos+1] = u
    prev[pos+1] = head[v]
    head[v] = pos+1
    return pos+2


@njit(cache=True)
def dfs(head,dst,prev):
    """The tree edge into each child encodes one possible separation."""
    n = len(head)
    mid = n//2
    par = np.full(n,-1,np.int32)
    seen = np.full(n,-1,np.int32)
    low = np.full(n,-1,np.int32)
    e = np.arange(n,dtype=np.int32)
    g = e.copy()
    se = np.ones(n,np.int32)
    sg = np.ones(n,np.int32)
    step = 0
    for start in range(mid):
        if seen[start]>=0:
            continue
        v = start
        seen[v] = low[v] = step
        step += 1
        while v>=0:
            edge = head[v]
            if edge<0:
                u = par[v]
                if u>=0:
                    if not (u>=mid and v>=mid and low[v]>seen[u]):
                        m.join(e,se,u,v)
                    if not (u>=mid and low[v]>=seen[u]):
                        m.join(g,sg,u,v)
                    low[u] = min(low[u],low[v])
                v = u
            else:
                w = dst[edge]
                head[v] = prev[edge]
                if seen[w]<0:
                    par[w] = v
                    seen[w] = low[w] = step
                    step += 1
                    v = w
                elif w!=par[v]:
                    low[v] = min(low[v],seen[w])
    if step!=n:
        raise ValueError("Unvisited proxy")
    return e,g


@njit(cache=True)
def least(parent,genes,array):
    first = np.full(len(parent),np.iinfo(np.int32).max,np.int32)
    for i in range(len(genes)):
        pos = c.root(parent,i)
        parent[i] = pos  # Path halving need not point directly to the root.
        first[pos] = min(first[pos],genes[i])
    for i in range(len(genes)):
        array[i] = first[parent[i]]


@njit(cache=True)
def compute(ix,x,y,optional,offset):
    first = np.empty(ix.offset[-1],np.int32)
    second = np.empty_like(first)
    for s in range(len(ix.span)):
        lo,mid,hi = ix.span[s]
        n = hi-lo
        head = np.full(2*n,-1,np.int32)
        dst = np.empty(2*(n+offset[hi]-offset[lo]),np.int32)
        prev = np.empty_like(dst)
        pos = 0
        for i in range(n):
            pos = adjacent(head,dst,prev,pos,i,i+n)
        for j in range(offset[lo],offset[hi]):
            v = y[j]-lo
            if 0<=v<n:
                k = n if optional[j] else 0
                pos = adjacent(head,dst,prev,pos,x[j]-lo+k,v+k)
        e,g = dfs(head,dst,prev)
        least(e,ix.order[lo:hi],first[ix.offset[s]:ix.offset[s+1]])
        least(g,ix.order[lo:hi],second[ix.offset[s]:ix.offset[s+1]])
    return first,second


def represent(ix,basis,proposals):
    n = len(ix.order)
    for batch in (basis,proposals):
        if (np.any(batch<0) or np.any(batch//n>=batch%n)
                or np.any(np.diff(batch)<=0)):
            raise ValueError("Need simple undirected graph")
    x,y = np.divmod(np.r_[basis,proposals],n)
    x,y = ix.rank[x],ix.rank[y]
    order = np.argsort(x,kind="stable")
    if 2*(len(order)+n)>=2**31:
        raise ValueError("Too many edges")
    offset = np.r_[0,np.bincount(x,minlength=n).cumsum()]
    return compute(ix,x[order],y[order],order>=len(basis),offset)


def contained(ix,a,b):
    """Check every restricted equivalence class of a refines b."""
    return np.array_equal(m.intersect(ix,a,b),a)


def run(ds,dest):
    ti.validate()
    dest.mkdir()
    clock,stats = {},[]
    with timed(clock,"data"):
        d = c.f.cl.Input(ds)
        ix,lca,atom,dirty,old,good,tree,stamps = c.state(d)
        folder,receipt = c.t.s.prior("R635",ds)
        meta = read(folder/"verified.json")
        if meta["code"]!=digest(c.__file__):
            raise ValueError("Changed parent")
        g = ti.compact(old["groups"])
        taxa = int(d.sp.max())+1
        basis = np.sort(tree)
        control = ti.cache(d,"R635","control")["labels"]
    for name,keys in c.nominations(d,stamps):
        with timed(clock,name):
            original = ti.cache(d,"R635",name)["labels"]
            proposals = c.eligible(keys,d.n,dirty,atom)
            e,h = represent(ix,basis,proposals)
            if not (contained(ix,control,h) and contained(ix,h,e) and contained(ix,e,original)):
                raise ValueError("Non-nested robustness")
            for tag,labels in zip(LEVELS,(e,h),strict=True):
                block,size,extra,limited = m.summarize(ix,labels,g,good,taxa)
                census = dict(layer=name,level=tag,offered=len(proposals),
                     active=int((extra>0).sum()),calls=int(extra.sum()),
                     largest=int(size[extra>0].max(initial=0)),
                     limited=int(extra[limited].sum()))
                if name=="control" and (extra.any() or not np.array_equal(control,labels)):
                    raise ValueError("Changed control")
                stats.append(census)
                print(census,flush=True)
                if name!="control":
                    np.savez_compressed(dest/f"{name}_{tag}.npz",labels=labels)
    if meta["inputs"]!=stamps or len(stats)!=2*len(c.NAMES):
        raise ValueError("Mismatched sources")
    table(dest/"census.tsv",stats)
    ti.validate()
    write(dest/"verified.json",dict(code=digest(__file__),clock=clock,job=os.environ["SLURM_JOB_ID"],
        dataset=ds,source=receipt,files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
