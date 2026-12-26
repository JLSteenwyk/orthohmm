"""R401. Reciprocal HMM-supported coalescence up a fixed species guide."""
from collections import defaultdict
import os
import sys

import numpy as np
from common import HERE, REC, digest, timed, write
from panel import rows
from partial_review import source
from reference import contains, packed
from report import table
import hierarchy_input as prior

MODES = ("peak","balanced")


def postorder(lca, size):
    if not np.array_equal(lca,lca.T) or not np.array_equal(np.diag(lca),np.arange(len(lca))):
        raise ValueError("Not an LCA table")
    children = defaultdict(list)
    for g in range(len(lca)-1):
        ancestors = np.flatnonzero(lca[g]==np.arange(len(lca)))
        if len(ancestors)<2 or ancestors[0]!=g or ancestors[1]<size:
            raise ValueError("Guide not postordered")
        children[int(ancestors[1])].append(g)
    if set(children)!=set(range(size,len(lca))) or any(len(x)<2 for x in children.values()):
        raise ValueError("Unavailable or unary guide")
    return [(u,children[u]) for u in sorted(children)]


def affinity(scores,left,right,mode):
    if mode=="peak":
        return np.maximum.reduceat(np.maximum.reduceat(scores,left,axis=0),right,axis=1)
    if mode!="balanced":
        raise ValueError("Unknown metric")
    # A missing match contributes zero even if other members connect.
    count_a = np.diff(np.r_[left,len(scores)])
    count_b = np.diff(np.r_[right,scores.shape[1]])
    a = np.add.reduceat(np.maximum.reduceat(scores,right,axis=1),left,axis=0) / count_a[:,None]
    b = np.add.reduceat(np.maximum.reduceat(scores,left,axis=0),right,axis=1) / count_b
    return np.minimum(a,b)


def top(labels):
    ix = np.argmax(labels,axis=1)
    value = labels[np.arange(len(ix)),ix]
    if labels.shape[1]==1:
        return ix, (value>0).astype(float)
    second = np.partition(labels,-2,axis=1)[:,-2]
    gap = np.divide(value-second,value,out=np.zeros(len(value)),where=value>0)
    return ix,gap


def matches(scores):
    a,g = top(scores)
    b,h = top(scores.T)
    if np.any(scores<0) or not np.isfinite(scores).all():
        raise ValueError("Invalid weight")
    for i,j in enumerate(a):
        if b[j]==i and min(g[i],h[j])>1e-12:
            yield i,j,min(g[i],h[j]),scores[i,j]


def order(items):
    ids = np.concatenate([x for x,l in items])
    offsets = np.cumsum([0]+[len(x) for x,l in items[:-1]],dtype=np.int32)
    return ids,offsets


def infer(guide,sp,matrix,mode):
    live = defaultdict(list)
    for i,taxon in enumerate(sp):
        live[int(taxon)].append((np.array([i],np.int32),1.))
    calls = []
    for node, children in guide:
        groups = [live.pop(c) for c in children if c in live]
        if not groups:
            continue
        if len(groups)!=2:
            live[node] = [g for part in groups for g in part]
            continue
        a,b = groups
        x,ix = order(a)
        y,iy = order(b)
        affinity_ = affinity(matrix[np.ix_(x,y)],ix,iy,mode)
        left,right = set(),set()
        for i,j,gap,val in matches(affinity_):
            left.add(i)
            right.add(j)
            u,v = a[i][0],b[j][0]
            floor = min(gap,a[i][1],b[j][1])
            joined = np.sort(np.r_[u,v])
            live[node].append((joined,floor))
            calls.append((u,v,gap,floor,val))
        live[node].extend(g for i,g in enumerate(a) if i not in left)
        live[node].extend(g for i,g in enumerate(b) if i not in right)
    roots, = live.values()
    cluster = np.full(len(sp),-1,np.int32)
    for indices,v in roots:
        if len(np.unique(sp[indices]))!=len(indices) or np.any(cluster[indices]>=0):
            raise ValueError("Duplicate lineage")
        cluster[indices] = indices.min()
    if np.min(cluster)<0 or len(calls)!=len(sp)-len(roots):
        raise ValueError("Lost lineage")
    return cluster,calls


def panel(z):
    n = len(z["sp"])
    label = z["membership"]
    genes = np.flatnonzero(label>=0)
    genes = genes[np.argsort(label[genes],kind="stable")]
    ix = np.r_[0,np.cumsum(np.bincount(label[genes]))]
    a,b = np.divmod(z["keys"],n)
    if np.any(label[a]!=label[b]) or np.any(label[a]<0):
        raise ValueError("Wrong family")
    score = np.maximum(z["forward"],z["reverse"])
    at = np.argsort(label[a],kind="stable")
    index = np.searchsorted(label[a[at]],np.arange(len(ix)))
    for k in range(len(ix)-1):
        g = genes[ix[k]:ix[k+1]]
        e = at[index[k]:index[k+1]]
        if len(g)>1000 or len(g)<2:
            raise ValueError("Size")
        w = np.zeros((len(g),len(g)))
        x,y = (np.searchsorted(g,side[e]) for side in (a,b))
        w[x,y] = w[y,x] = score[e]
        yield g,w


def traverse(z):
    n = len(z["sp"])
    guide = postorder(z["lca"],int(z["sp"].max())+1)
    groups = {k:np.arange(n,dtype=np.int32) for k in MODES}
    found = {k:[] for k in MODES}
    for g,w in panel(z):
        for mode in MODES:
            cluster,events = infer(guide,z["sp"][g],w,mode)
            groups[mode][g] = g[cluster]
            for u,v,gap,floor,value in events:
                x = np.repeat(g[u],len(v))
                y = np.tile(g[v],len(u))
                found[mode].append((packed(x,y,n),gap,floor,value))
    for mode in MODES:
        calls,gap,floor,weight = zip(*found[mode],strict=True)
        k = np.concatenate(calls)
        count = np.array(list(map(len,calls)))
        order = np.argsort(k)
        keys = k[order]
        sizes = np.bincount(groups[mode])
        if (np.any(np.diff(keys)<=0) or int(np.sum(sizes*(sizes-1)//2))!=len(keys)
                or np.any(groups[mode][keys//n]!=groups[mode][keys%n])):
            raise ValueError("Not a partition of the calls")
        measures = [np.repeat(x,count)[order] for x in (gap,floor,weight)]
        yield mode,dict(lineage=groups[mode],keys=keys,gap=measures[0],floor=measures[1],
                        affinity=measures[2],direct=contains(z["keys"],keys),
                        both=contains(z["keys"][(z["forward"]>0)&(z["reverse"]>0)],keys),
                        tree=contains(z["tree"],keys),rbh=contains(z["rbh"],keys))


def inputs(name):
    if sum(float(r["max_gain"]) for r in rows(HERE/"R400_bounds.tsv") if r["channel"]=="connected")<.010:
        raise ValueError("Not authorized")
    label = REC/f"results/R400-{name}"
    r, = (q for q in rows(HERE/"R400_jobs.tsv") if q["dataset"]==name)
    if source(label,r["sha256"])["code"]!=digest(prior.__file__):
        raise ValueError("Different hit selection")
    with np.load(label/"graph.npz") as graph:
        return r["sha256"],dict(graph)


def run(name,dest):
    prior.validate()
    dest.mkdir()
    clock,stats = {},[]
    with timed(clock,"load"):
        stamp,z = inputs(name)
    with timed(clock,"recursion"):
        for method,result in traverse(z):
            np.savez_compressed(dest/(method+".npz"),**result)
            stats.append(dict(method=method,calls=len(result["keys"]),
                 **{k:int(result[k].sum()) for k in ("direct","both","tree","rbh")},
                 with_margin=int((result["gap"]>=.1).sum()),retained_floor=int((result["floor"]>=.1).sum())))
    table(dest/"inference.tsv",stats)
    write(dest/"verified.json",dict(dataset=name,clock=clock,code=digest(__file__),input=stamp,
          job=os.environ["SLURM_JOB_ID"],files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
