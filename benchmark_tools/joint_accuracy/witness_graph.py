"""J004: observed HMM neighborhoods; no truth or simulation metadata."""
from collections import Counter
from dataclasses import dataclass
from pathlib import Path
from typing import NamedTuple

import numpy as np
from numba import njit
from Bio import SeqIO
from scipy.sparse import csr_matrix
from common import WORKING
from joint_scores import labels


LIMIT = 200


class Graph(NamedTuple):
    start: np.ndarray
    target: np.ndarray
    value: np.ndarray
    species: np.ndarray
    best: np.ndarray
    top: np.ndarray
    runner: np.ndarray
    diag: np.ndarray


@dataclass
class Observed:
    names: list
    graph: Graph
    lengths: np.ndarray
    group: np.ndarray
    source: np.ndarray
    atom: np.ndarray


@njit(cache=True)
def _assemble(n,sp,q,t,s):
    # Scatter by query and collapse repeated observations before building CSR.
    start = np.zeros(n+1,np.int64)
    for i in range(len(q)):
        if min(q[i],t[i])<0 or max(q[i],t[i])>=n or not np.isfinite(s[i]) or s[i]<=0:
            raise ValueError("Unexpected HMM hit")
        start[q[i]+1]+=1
    start = np.cumsum(start)
    order = np.empty(len(q),np.int64)
    pos = start.copy()
    for i in range(len(q)):
        order[pos[q[i]]] = i
        pos[q[i]]+=1
    target = np.empty(len(q),np.int32)
    value = np.empty(len(q))
    diag = np.zeros(n)
    seen = np.full(n,-1,np.int64)
    best = np.full((n,sp.max()+1),-1,np.int32)
    top = np.zeros(best.shape)
    runner = np.zeros(best.shape)
    k = 0
    for x in range(n):
        lo = start[x]
        start[x] = k
        for j in range(lo,start[x+1]):
            i = order[j]
            y,v = t[i],s[i]
            if seen[y]>=start[x]:
                if value[seen[y]]!=v:
                    raise ValueError("Conflicting HMM evidence")
                continue
            target[k],value[k],seen[y] = y,v,k
            k+=1
            if y==x:
                diag[x] = v
                continue
            d = sp[y]
            if v>top[x,d]:
                runner[x,d] = top[x,d]
                best[x,d],top[x,d] = y,v
            elif v>runner[x,d]:
                runner[x,d] = v
    start[-1] = k
    # Never turn a tie into a witness via the order of the gene identifiers.
    for x in range(n):
        for d in range(top.shape[1]):
            if top[x,d]==runner[x,d]:
                best[x,d] = -1
    return start,target[:k],value[:k],best,top,runner,diag


def graph(species,q,t,s):
    sp = np.asarray(species, np.int32)
    q,t,s = map(np.asarray,(q,t,s))
    n = len(sp)
    if (sp.ndim!=1 or n<4 or sp.min()<0 or sp.max()>=n or q.ndim!=1 or
            q.shape!=t.shape or q.shape!=s.shape or q.dtype.kind!="i" or t.dtype.kind!="i"):
        raise ValueError("Malformed sparse table")
    start,target,value,best,top,runner,diag = _assemble(n,sp,q,t,s)
    matrix = csr_matrix((value,target,start),shape=(n,n),copy=False)
    matrix.sort_indices()
    return Graph(matrix.indptr,matrix.indices,matrix.data,sp,best,top,runner,diag)


@njit(cache=True)
def score(h,x,y):
    start,end = h.start[x],h.start[x+1]
    lo,hi = start,end
    while lo < hi:
        mid = (lo+hi)//2
        if h.target[mid]<y:
            lo = mid+1
        else:
            hi = mid
    return h.value[lo] if lo!=end and h.target[lo]==y else 0.


def atoms(sp, group, source):
    # Never subdivide a reconciled source within a final root. Multiple
    # single-copy sources can be projected together without a common tree.
    taxa = Counter(zip(source,sp))
    dup = {v for (v,_),n in taxa.items() if n>1}
    index = {}
    result = np.empty(len(sp),np.int32)
    for i,(p,c) in enumerate(zip(group,source)):
        key = (p,c) if c in dup else (p,-i-1)
        result[i] = index.setdefault(key,len(index))
    return result


def load_observed(root, mode):
    if mode not in ("seq","phy"):
        raise ValueError("Unknown mode")
    root = Path(root)
    out = root/"out"
    work = out/WORKING
    cp = work/"high_sensitivity_checkpoint"
    names = (cp/"gene_names.txt").read_text().splitlines()
    if len(set(names))!=len(names):
        raise ValueError("Repeated gene")
    def load(key):
        return np.load(cp/f"{key}.npy",mmap_mode="r",allow_pickle=False)
    sp = load("gene_to_species")
    if len(names)!=len(sp):
        raise ValueError("Mismatched species")
    lengths = {}
    for file in sorted((root/"input").iterdir()):
        with file.open() as f:
            for seq in SeqIO.parse(f,"fasta"):
                if seq.id in lengths or not seq.seq:
                    raise ValueError("Non-unique or empty protein")
                lengths[seq.id] = len(seq.seq)
    if set(names)!=lengths.keys():
        raise ValueError("Inconsistent FASTA")
    sizes = np.fromiter((lengths[k] for k in names),np.int32,count=len(names))
    groups = labels(out/"orthohmm_orthogroups.txt",names,True)
    group = np.array([groups[k] for k in names],np.int32)
    if mode=="phy":
        c = labels(work/"phylogeny_candidate_superfamilies.txt",names)
        src = np.array([c[k] for k in names],np.int32)
        atom = atoms(sp,group,src)
    else:
        src = np.arange(len(sp),dtype=np.int32)
        atom = src
    h = graph(sp,load("hit_queries"),load("hit_targets"),load("hit_scores"))
    return Observed(names,h,sizes,group,src,atom)


@njit(cache=True)
def _links(h, groups, sizes, lengths):
    result = []
    n = len(sizes)
    for i,a in enumerate(groups):
        p = h.species[i]
        if sizes[a]>=LIMIT:
            continue
        for q in range(h.best.shape[1]):
            j = h.best[i,q]
            if q==p or j<=i or h.best[j,p]!=i:
                continue
            b = groups[j]
            if a==b or sizes[a]+sizes[b]>LIMIT:
                continue
            if (h.runner[i,q]>.95*h.top[i,q] or h.runner[j,p]>.95*h.top[j,p]
                    or 4*min(lengths[i],lengths[j]) < 3*max(lengths[i],lengths[j])):
                continue
            result.append(min(a,b)*n+max(a,b))
    return np.asarray(result,np.int64)


@dataclass
class Candidates:
    # Entries with the same group on both sides are split proposals.
    left: np.ndarray
    right: np.ndarray
    start: np.ndarray
    x: np.ndarray
    y: np.ndarray


def boundaries(obs):
    g = obs.group
    sp = obs.graph.species
    counts = np.bincount(g)
    if 0 in counts or sp.shape!=g.shape:
        raise ValueError("Noncompact partition")
    order = np.argsort(g,kind="stable")
    offsets = np.r_[0,np.cumsum(counts)]
    sets = [order[lo:hi] for lo,hi in zip(offsets,offsets[1:])]
    proposals = []
    for u,row in enumerate(sets):
        if (2<=len(row)<=LIMIT and len(set(obs.atom[row]))>1 and
                len(set(sp[row]))>1):
            proposals.append((u,u))
    for key in np.unique(_links(obs.graph,g,counts,obs.lengths)):
        u,v = divmod(int(key),len(sets))
        first,second = sets[u],sets[v]
        if (set(sp[first]).isdisjoint(sp[second]) and
                set(obs.source[first]).isdisjoint(obs.source[second])):
            proposals.append((u,v))
    return sets,proposals


def blocks(sets,proposals,sp):
    left,right,x,y,start = [],[],[],[],[0]
    for u,v in proposals:
        if u==v:
            i,j = np.triu_indices(len(sets[u]),1)
            a,b = sets[u][i],sets[u][j]
            mask = sp[a]!=sp[b]
            a,b = a[mask],b[mask]
        else:
            a = np.repeat(sets[u],len(sets[v]))
            b = np.tile(sets[v],len(sets[u]))
            if np.any(sp[a]==sp[b]):
                raise ValueError("Taxon overlap")
        if not len(a):
            raise ValueError("No observable contrast")
        left.append(u)
        right.append(v)
        x.append(np.minimum(a,b))
        y.append(np.maximum(a,b))
        start.append(start[-1]+len(a))
    def packed(parts):
        return np.concatenate(parts).astype(np.int32) if parts else np.empty(0,np.int32)
    return Candidates(np.array(left,np.int32),np.array(right,np.int32),
                      np.array(start,np.int64),packed(x),packed(y))
