"""R262. Agreement among parallel HMM matchings in mixed sequence families."""
import os
import sys

import numpy as np
from numba import njit

from teacher_data import Input
from orthohmm.recovery_evidence import Leaders
from common import REC,digest,write,timed,equivalent
from report import table
from screen_combine import cache
from stress_cli import validate

MARGIN = .05
CAP = 300


@njit(cache=True)
def contrast(n,a,b,offset,weights):
    """Each species block contributes a centered partial permutation, not transitive edges."""
    matrices = np.zeros((3,n,n),np.float64)
    for k in range(len(offset)-1):
        start,end = offset[k],offset[k+1]
        m = end-start
        if m<2:
            continue
        scale = weights[start:end].mean()/(m-1)
        for i in range(start,end):
            for j in range(start,end):
                x,y = a[i],b[j]
                value = scale*(int(i==j)-1./m)
                matrices[k%3,x,y] += value
                matrices[k%3,y,x] += value
    return matrices


def position(affinity):
    active = np.flatnonzero(np.abs(affinity).sum(axis=1)>0)
    result = np.zeros(len(affinity),np.int8)
    if len(active)<4:
        return result,0.,0.
    a = affinity[np.ix_(active,active)]
    scale = np.sqrt(np.abs(a).sum(axis=1))
    eig,axes = np.linalg.eigh(a/(scale[:,None]*scale[None,:]))
    gap = eig[-1]-eig[-2]
    # Exclude tied eigenspaces. Pin orientation at the first non-negligible loading.
    if gap<=1e-6:
        return result,float(eig[-1]),float(gap)
    v = axes[:,-1]
    anchored = np.abs(v)>=.10/np.sqrt(len(v))
    sign = np.sign(v[anchored])
    result[active[anchored]] = (sign*sign[0]).astype(np.int8)
    return result,float(eig[-1]),float(gap)


def agreement(ref,test):
    overlap = (ref!=0)&(test!=0)
    if not overlap.any():
        return 0.
    same = int((ref[overlap]==test[overlap]).sum())
    return max(same,int(overlap.sum())-same)/np.count_nonzero(ref)


@njit(cache=True)
def fill(genes,sp,h,anchor):
    """Extend using original anchors only. Unresolved copies stay in the larger lineage."""
    direction = anchor.copy()
    major = 1 if np.sum(anchor)>=0 else -1
    votes = np.zeros((len(genes),2),np.float64)
    for i,x in enumerate(genes):
        for j in range(h.offsets[x],h.offsets[x+1]):
            y = h.target[j]
            if sp[x]==sp[y]:
                continue
            k = np.searchsorted(genes,y)
            if k==len(genes) or genes[k]!=y:
                continue
            w = float(h.score[j])-float(h.runner_up[j])
            if w>0:
                if anchor[k]!=0:
                    votes[i,int(anchor[k]>0)] += w
                if anchor[i]!=0:
                    votes[k,int(anchor[i]>0)] += w
    unresolved = 0
    for i in range(len(genes)):
        if anchor[i]:
            continue
        a,b = votes[i]
        if a+b==0 or max(a,b)<.6*(a+b):
            unresolved += 1
            direction[i] = major
        else:
            direction[i] = 1 if b>a else -1
    return direction,unresolved


def proposal(genes,sp,h,a,b,margin,rarity):
    local = sp[genes]
    width = rarity.shape[0]
    lo,hi = np.minimum(sp[a],sp[b]),np.maximum(sp[a],sp[b])
    pair = lo*width+hi
    order = np.argsort(pair,kind="stable")
    key,offset,counts = np.unique(pair[order],return_index=True,return_counts=True)
    if np.sum(counts>=2)<3:
        return
    x,y = np.searchsorted(genes,a),np.searchsorted(genes,b)
    if not np.array_equal(genes[x],a) or not np.array_equal(genes[y],b):
        raise ValueError("Wrong family")
    swap = sp[a]>sp[b]
    u,v = np.where(swap,y,x)[order],np.where(swap,x,y)[order]
    mats = contrast(len(genes),u,v,np.r_[offset,len(a)],margin[order])
    affinity = mats.sum(axis=0)
    anchor,maximum,gap = position(affinity)
    if not (np.any(anchor>0) and np.any(anchor<0)):
        return
    stable = min(agreement(anchor,position(affinity-block)[0]) for block in mats)
    sign,unresolved = fill(genes,sp,h,anchor)
    shared = np.intersect1d(local[anchor>0],local[anchor<0])
    if len(shared)<3:
        return
    broken = sign[x]!=sign[y]
    inside = (anchor[u]==anchor[v])&(anchor[u]!=0)
    pos = np.logical_or.reduceat(inside&(anchor[u]>0),offset)
    neg = np.logical_or.reduceat(inside&(anchor[u]<0),offset)
    support = pos&neg
    distant = rarity[key//width,key%width]
    info = dict(genes=len(genes),fixed=int((anchor!=0).sum()),unknown=unresolved,
          shared=len(shared),links=len(a),parallel=int(np.sum(counts>=2)),
          joint=int(support.sum()),broad=int((support&distant).sum()),gap=gap,maximum=maximum,
          held=stable,lost=float(margin[broken].sum()/margin.sum()),crossed=int(broken.sum()))
    return sign,info


def prepare(g,sp,h,x,y,gap):
    if np.any(g[x]!=g[y]) or np.any(sp[x]==sp[y]) or np.any(x>=y):
        raise ValueError("Invalid reciprocal input")
    if not len(sp):
        return np.empty(0,np.int8),[],dict(eligible=0,with_contrast=0,sized_out=0)
    sp = sp.astype(np.int32,copy=False)
    width = int(sp.max())+1
    use = gap>=MARGIN
    x,y,gap = x[use],y[use],gap[use]
    # Low sharing is only a tree-free proxy for taxonomic breadth.
    n = np.bincount(sp)
    counts = np.bincount(sp[x]*width+sp[y],minlength=width**2).reshape(width,width)
    sharing = 2.*(counts+counts.T)/np.maximum(1,n[:,None]+n[None,:])
    sample = sharing[np.triu_indices(width,1)]
    rarity = (sharing>0)&(sharing<=np.median(sample)) if len(sample) else sharing>0
    group_size = np.bincount(g)
    key,multiplicity = np.unique(g.astype(np.int64)*width+sp,return_counts=True)
    copies = np.bincount(key[multiplicity>=2]//width,minlength=len(group_size))
    eligible = np.flatnonzero((copies>=3)&(group_size<=CAP))
    gene_order = np.argsort(g,kind="stable")
    stop = np.r_[0,np.cumsum(group_size)]
    hits = np.isin(g[x],eligible)
    links = np.flatnonzero(hits)
    ids = links[np.argsort(g[x[links]],kind="stable")]
    edge = np.r_[0,np.cumsum(np.bincount(g[x[ids]],minlength=len(group_size)))]
    moves = np.zeros(len(g),np.int8)
    records = []
    for i in eligible:
        genes = gene_order[stop[i]:stop[i+1]]
        inside = ids[edge[i]:edge[i+1]]
        if len(inside)<6:
            continue
        result = proposal(genes,sp,h,x[inside],y[inside],gap[inside],rarity)
        if result is not None:
            sign,summary = result
            moves[genes] = sign
            records.append(dict(parent=int(i),**summary))
    return moves,records,dict(eligible=len(eligible),with_contrast=len(records),sized_out=int((group_size>CAP).sum()))


def run(name,dest):
    validate()
    dest.mkdir()
    clock = {}
    with timed(clock,"inputs"):
        d = Input(name)
        source = cache(d,"R201","prior")
        g = source["groups"]
        if not equivalent(g,cache(d,"R135","seq")["groups"]):
            raise ValueError("Wrong sequence families")
        h = Leaders(*(source[k] for k in ("offset","target","score","runner")))
    with timed(clock,"contrast"):
        signs,items,summary = prepare(g,d.sp,h,*(source[k] for k in ("x","y","gap")))
        table(dest/"counts.tsv",[summary])
        if items:
            table(dest/"events.tsv",items)
        np.savez_compressed(dest/"decisions.npz",signs=signs,groups=g,
                **{k:np.array([r[k] for r in items]) for k in (items[0] if items else {})})
    write(dest/"verified.json",dict(code=digest(__file__),dataset=d.name,job=os.environ["SLURM_JOB_ID"],
          clock=clock,prior=digest(REC/f"results/R201-{name}/verified.json"),
          files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
