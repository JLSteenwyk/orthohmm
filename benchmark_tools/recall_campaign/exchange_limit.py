"""R308. Oracle capacity of reciprocal, species-compatible outside exchanges."""
import os
import sys

import numpy as np
from scipy.optimize import linear_sum_assignment

import copy_mosaic as model
from common import REC,read,write,digest,timed
from report import table
from reference import Dataset,contains
from screen_islands import controls
from screen_combine import cache
from screen_conflicts import remove
from scores import Outcome,flatten


def feasible(primary,g,sp,active,edges,occupied):
    n = len(g)
    _,start = np.unique(primary,return_index=True)
    roots = g[start]
    order = np.argsort(roots,kind="stable")
    counts = np.bincount(roots,minlength=n)
    sorted_sources = primary[start[order]]
    offset = np.cumsum(counts)-counts
    src,dst = np.divmod(edges,n)
    use = active[src]&(counts[src]==2)
    a,b = src[use],dst[use]
    left,right = sorted_sources[offset[a]],sorted_sources[offset[a]+1]
    if np.any(a==b):
        raise ValueError("External neighbors only")
    if occupied:
        p = model.trial.rec.composition(primary,sp)[2]
        target = model.trial.rec.composition(g,sp)[2]
        x = np.any(p[left]&target[b],axis=1)
        y = np.any(p[right]&target[b],axis=1)
        first,second = ~x&y,x&~y
        two = ((np.bincount(a[first],minlength=n)>0)&(np.bincount(a[second],minlength=n)>0))
    else:
        first = second = np.ones(len(a),bool)
        two = np.bincount(a,minlength=n)>=2
    keep = two[a]
    result = []
    for source,enabled in ((left,first),(right,second)):
        idx = keep&enabled
        result.append(source[idx].astype(np.int64)*n+b[idx])
    return two,np.unique(np.concatenate(result))


def maximum(edge,n):
    if not len(edge):
        return 0
    a,b = np.divmod(edge,n)
    _,u = np.unique(a,return_inverse=True)
    _,v = np.unique(b,return_inverse=True)
    w = np.zeros((int(u.max())+1,int(v.max())+1),np.int64)
    np.add.at(w,(u,v),1)
    match = linear_sum_assignment(w,maximize=True)
    return int(w[match].sum())


def capacity(r,g,primary,edges,before,filtered):
    who = np.flatnonzero(r.positive&~before.pred&r.eligible)
    a,b = r.x[who],r.y[who]
    direct = primary[a].astype(np.int64)*len(g)+g[b]
    reverse = primary[b].astype(np.int64)*len(g)+g[a]
    one,other = contains(edges,direct),contains(edges,reverse)
    indices = np.r_[who[one],who[other]]
    link = np.r_[direct[one],reverse[other]]
    family = r.fi[indices] if r.name!="VGNC" else np.zeros(len(link),np.int64)
    bound = before.components(before.tp,filtered.fp,r.positive&~before.pred)
    total = 0
    for i in np.unique(family):
        hits = family==i
        # Grant both orientations of the same credit but cap by distinct pairs.
        number = min(len(np.unique(indices[hits])),maximum(link[hits],len(g)))
        if number>bound[i,2]:
            raise ValueError("Excess credit")
        total += number
        bound[i,:] += np.array([number,0,-number])
    result = flatten(r,bound)
    return dict(reachable=int((one|other).sum()),assignable=total,removed_fp=len(before.fp-filtered.fp),
                max_f1=result[2],max_gain=result[2]-before.score[2])


def run(name,dest):
    model.validate()
    dest.mkdir()
    clock = {}
    parent = REC/f"results/R306-{name}"
    with timed(clock,"inputs"):
        proof = read(parent/"verified.json")
        if (proof["model"]!=digest(model.__file__) or proof["dataset"]!=name or
                any(digest(parent/f)!=s for f,s in proof["files"].items())):
            raise ValueError("Changed R306")
        d = Dataset(name)
        *_,primary,_ = controls(d)
        origin = cache(d,"R135","phy")
        g,native = origin["groups"],origin["keys"]
        with np.load(parent/"opposition.npz") as saved:
            keys = saved["keys"]
            stats = {k:saved[k] for k in model.CHANNELS}
        owner = np.empty(len(g),g.dtype)
        owner[primary] = g
        if not np.array_equal(owner[primary],g):
            raise ValueError("Unsupported split")
        old = [Outcome(r,pairs=native) if r.qfo else Outcome(r,groups=g) for r in d.refs]
    out = []
    with timed(clock,"bound"),np.load(parent/"edges.npz") as saved:
        for tag,active,drop in model.choices(g,keys,origin["islands"],stats):
            if not tag.endswith("_all_any"):
                continue
            channel = tag[0]
            adjacency = saved[channel]
            pred = model.project(primary,g,active)
            for policy,occupied in (("broad",False),("disjoint",True)):
                two,edges = feasible(primary,g,d.sp,active,adjacency,occupied)
                for r,before in zip(d.refs,old,strict=True):
                    filtered = remove(r,before,drop) if r.qfo else Outcome(r,groups=pred)
                    out.append(dict(channel=channel,endpoint=r.name,policy=policy,roots=int(two.sum()),
                         choices=len(edges),**capacity(r,g,primary,edges,before,filtered)))
        table(dest/"bounds.tsv",out)
    write(dest/"verified.json",dict(dataset=name,job=os.environ["SLURM_JOB_ID"],clock=clock,
          source=digest(__file__),parent=digest(parent/"verified.json"),files={"bounds.tsv":digest(dest/"bounds.tsv")}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
