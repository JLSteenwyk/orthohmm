"""R636. Intersect guide closures without expanding any pair products."""
from itertools import product
import os
import sys

import numpy as np
from numba import njit

import clade_maps as c
from common import REC,digest,read,timed,write
from report import table

ti = c.ti
SEARCH = ("base","iter","stable","peak","balanced")
TREES = c.t.NAMES
DUOS = (("base","iter"),("stable","peak"),("stable","balanced"),("peak","balanced"))
ROSTER = (*((k,) for k in SEARCH+TREES),*product(SEARCH,TREES),*DUOS,
          *((a,b,z) for a,b in (DUOS[0],DUOS[-1]) for z in ("global","parents","twice")))


@njit(cache=True)
def intersect(ix,left,right):
    """Refine the left blocks by the right. Labels are minimum gene IDs."""
    n = len(ix.order)
    head = np.full(n,-1,np.int32)
    back = np.empty(n,np.int32)
    minimum = np.empty(n,np.int32)
    seen = np.full(n,-1,np.int64)
    out = np.empty_like(left)
    for s in range(len(ix.span)):
        lo,_,hi = ix.span[s]
        off = ix.offset[s]-lo
        for i in range(lo,hi):
            u = left[off+i]
            back[i] = head[u]
            head[u] = i
        for i in range(lo,hi):
            u = left[off+i]
            j = head[u]
            if j<0:
                continue
            while j>=0:
                v = right[off+j]
                if seen[v]!=off+i:
                    minimum[v] = ix.order[j]
                    seen[v] = off+i
                else:
                    minimum[v] = min(minimum[v],ix.order[j])
                j = back[j]
            j = head[u]
            while j>=0:
                out[off+j] = minimum[right[off+j]]
                j = back[j]
            head[u] = -1
    return out


def grouped(ix,records,rule):
    if not rule:
        raise ValueError("Specify a graph")
    result = records[rule[0]]
    for name in rule[1:]:
        result = intersect(ix,result,records[name])
    return result


@njit(cache=True)
def join(parent,size,x,y):
    i,j = c.root(parent,x),c.root(parent,y)
    if i!=j:
        if size[i]<size[j]:
            i,j = j,i
        parent[j] = i
        size[i] += size[j]


@njit(cache=True)
def products(ix,labels,g):
    """A signature joins members only if BOTH species children are occupied."""
    n = len(ix.order)
    parent = np.arange(n,dtype=np.int32)
    size = np.ones(n,np.int32)
    charge = np.zeros(n,np.int64)
    left = np.zeros(n,np.int32)
    right = np.zeros(n,np.int32)
    anchor = np.full(n,-1,np.int32)
    for i in range(n):
        if anchor[g[i]]<0:
            anchor[g[i]] = i
        else:
            join(parent,size,i,anchor[g[i]])
    for s in range(len(ix.span)):
        lo,mid,hi = ix.span[s]
        off = ix.offset[s]-lo
        for j in range(lo,mid):
            left[labels[off+j]] += 1
        for j in range(mid,hi):
            right[labels[off+j]] += 1
        for j in range(lo,hi):
            u = labels[off+j]
            x = ix.order[j]
            if left[u]>0 and right[u]>0:
                join(parent,size,x,u)
                if j<mid:
                    charge[x] += right[u]
        for j in range(lo,hi):
            u = labels[off+j]
            left[u] = right[u] = 0
    for i in range(n):
        parent[i] = c.root(parent,i)
    return parent,charge


def summarize(ix,labels,g,good,taxa):
    n = len(g)
    block,charge = products(ix,labels,g)
    size = np.bincount(block,minlength=n)
    total = np.zeros(n,np.int64)
    np.add.at(total,block,charge)
    x,y = np.divmod(good,n)
    if not np.array_equal(block[x],block[y]):
        raise ValueError("Lost clean calls")
    extra = total-np.bincount(block[x],minlength=n)
    if np.any(extra<0):
        raise ValueError("Lost prior contacts")
    return block,size,extra,size<=4*taxa


def lookup(ref,ix,labels,lca,block):
    x,y = ref.x,ref.y
    if not ref.qfo:
        return ref.eligible & (block[x]==block[y])
    take = ref.eligible.copy()
    take[take] = c.available(ix,labels,ref.sp,lca,x[take],y[take])
    if np.any(block[x[take]]!=block[y[take]]):
        raise ValueError("Reach outside components")
    return take


def inputs(d):
    folder,proof = c.t.s.prior("R635",d.name)
    ix,lca,atom,dirty,prior,good,_,stamps = c.state(d)
    meta = read(folder/"verified.json")
    stored = ti.cache(d,"R635","index")
    if (meta["code"]!=digest(c.__file__) or
            any(meta["inputs"][k]!=v for k,v in stamps.items()) or
            any(not np.array_equal(stored[k],v) for k,v in ix._asdict().items())):
        raise ValueError("Changed clade coordinates")
    data = {}
    for layer in c.NAMES:
        z = ti.cache(d,"R635",layer)
        labels = z["labels"]
        if (len(labels)!=ix.offset[-1] or labels.min()<0 or labels.max()>=d.n
                or labels.dtype!=np.int32):
            raise ValueError("Damaged label stream")
        data[layer] = labels
    return proof,ix,lca,prior,good,data


def run(ds,dest):
    ti.validate()
    clock,report = {},[]
    dest.mkdir()
    with timed(clock,"maps"):
        d = c.f.cl.Input(ds)
        proof,ix,lca,prior,good,data = inputs(d)
        g = ti.compact(prior["groups"])
        taxa = int(d.sp.max())+1
        panel = c.t.s.judge(d,g,prior)
    if len(set(ROSTER))!=39:
        raise ValueError("Undeclared comparison")
    for rule in (("control",),*ROSTER):
        name = ".".join(rule)
        with timed(clock,name):
            labels = grouped(ix,data,rule)
            block,size,extra,limited = summarize(ix,labels,g,good,taxa)
            if name=="control" and (extra.any() or (size>0).sum()!=len(np.bincount(g))):
                raise ValueError("Different starting partition")
            hit = [lookup(r,ix,labels,lca,block) for r,_ in panel]
            for scope,mask in (("all",size>0),("limited",limited)):
                active = mask & (extra>0)
                for (r,before),possible in zip(panel,hit,strict=True):
                    reach = ti.ceiling(r,before,possible & mask[block[r.x]])
                    report.append(dict(rule=name,scope=scope,endpoint=r.name,
                        affected=int(active.sum()),calls=int(extra[active].sum()),
                        largest=int(size[active].max(initial=0)),genes=int(size[active].sum()),
                        **reach))
    table(dest/"capacity.tsv",report)
    ti.validate()
    write(dest/"verified.json",dict(dataset=ds,job=os.environ["SLURM_JOB_ID"],
        code=digest(__file__),parent=proof,clock=clock,
        files={"capacity.tsv":digest(dest/"capacity.tsv")}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
