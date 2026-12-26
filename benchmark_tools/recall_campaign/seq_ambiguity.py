"""R417. Count native opportunities inside the current all-cross-species Seq projection."""
from collections import Counter
import os
import sys

import numpy as np
from numba import njit
from common import HERE,REC,digest,timed,write
from family_space import compact
from panel import rows
from reference import Dataset
from report import table
from scores import Outcome,group_stats
from screen_bridge import get_hits
from screen_combine import cache
from stress_cli import validate
from official_recall import closure

LIMIT = 256


def prepare(groups,sp):
    if len(groups)!=len(sp) or not len(sp) or min(sp)<0:
        raise ValueError("Missing group or species")
    g = compact(groups)
    indices = np.lexsort((sp,g))
    size = np.bincount(g)
    active = np.flatnonzero((size>1)&(size<=LIMIT))
    starts = np.r_[0,np.cumsum(size)]
    offset = np.r_[0,np.cumsum(np.where(size<=LIMIT,size*size,0))]
    rank = np.empty(len(g),np.int32)
    rank[indices] = np.arange(len(g))-starts[g[indices]]
    return g,indices,starts,offset,active,rank


@njit(cache=True)
def fill(g,offset,rank,query,target,weight):
    affinity = np.zeros(offset[-1],np.float64)
    for j in range(len(query)):
        x,y = int(query[j]),int(target[j])
        i = g[x]
        if i!=g[y] or x==y or offset[i+1]==offset[i]:
            continue
        n = int(np.sqrt(offset[i+1]-offset[i]))
        a,b = offset[i]+rank[x]*n+rank[y],offset[i]+rank[y]*n+rank[x]
        if not np.isfinite(weight[j]):
            raise ValueError("Invalid score")
        if weight[j]>affinity[a]:
            affinity[a] = affinity[b] = weight[j]
    return affinity


@njit(cache=True)
def signature(groups,indices,starts,offset,rank,sp,weight,questions):
    answer = np.zeros((len(questions),8),np.int32)
    n = len(sp)
    for j in range(len(questions)):
        x,y = divmod(questions[j],n)
        i = groups[x]
        if i!=groups[y] or sp[x]==sp[y]:
            raise ValueError("Not a Seq cross pair")
        size = starts[i+1]-starts[i]
        answer[j,0] = size
        rival = 0
        for k in range(2):
            u = x if k==0 else y
            v = y if k==0 else x
            top = 0.
            for r in range(starts[i],starts[i+1]):
                a = indices[r]
                if sp[a]!=sp[v]:
                    continue
                answer[j,1+k] += 1
                if offset[i]!=offset[i+1]:
                    s = weight[offset[i]+rank[u]*size+rank[a]]
                    if a==v:
                        answer[j,3] = int(s>0)
                    else:
                        top = max(top,s)
            if offset[i]!=offset[i+1]:
                pair = weight[offset[i]+rank[u]*size+rank[v]]
                rival += int(top>pair)
                answer[j,5] += int(pair>top)
                answer[j,6] += int(pair>0. and pair==top)
            else:
                answer[j,7] = 1
        answer[j,4] = rival
    return answer


def questions(r,outcome):
    positive = r.keys[outcome.tp]
    negative = (r.keys[sorted(outcome.fp)] if r.macro else
                np.array([a*r.n+b for a,b in sorted(outcome.fp)],np.int64))
    if np.intersect1d(positive,negative).size:
        raise ValueError("Contradictory native labels")
    return positive,negative


def classify(values):
    _,a,b,direct,stronger,best,tied,skip = values.T
    kind = (a>1).astype(int)+(b>1)
    return dict(copies=kind,direct=direct,stronger=stronger,best=best,tied=tied,skipped=skip)


def inspect(ref,g,sp,prepared,matrix):
    _,indices,starts,offset,_,rank = prepared
    answer = Outcome(ref,groups=g)
    prior, = (q for q in rows(HERE/"R135_scores.tsv") if q["endpoint"]==ref.name and q["mode"]=="seq")
    if any(float(prior[k])!=answer.summary[k] for k in ("precision","recall","f1","fp","tp","fn")):
        raise ValueError("Different Seq control")
    signature_ = []
    for typ,keys in zip(("true","false"),questions(ref,answer),strict=True):
        info = signature(g,indices,starts,offset,rank,sp,matrix,keys)
        labels = classify(info)
        genes = g[keys//len(g)]
        for k in (-1,0,1,2):
            ok = np.ones(len(info),bool) if k==-1 else labels["copies"]==k
            block = dict(endpoint=ref.name,classification=typ,duplicated_sides=k,total=int(ok.sum()),
                         families=len(np.unique(genes[ok])),max_per_family=Counter(genes[ok]).most_common(1))
            block["max_per_family"] = (block["max_per_family"] or [(0,0)])[0][1]
            for col,flag in (("direct",info[:,3]>0),("excluded_size",info[:,7]>0),
                     ("one_stronger",info[:,4]==1),("both_stronger",info[:,4]==2),
                     ("reciprocal",info[:,5]==2),("positive_tie",info[:,6]>0)):
                block[col] = int((ok&flag).sum())
            signature_.append(block)
    return signature_


def run(dest):
    validate()
    dest.mkdir()
    clock = {}
    with timed(clock,"baseline"):
        d = Dataset("qfo")
        original = cache(d,"R135","seq")["groups"]
        z = prepare(original,d.sp)
        stats = group_stats(z[0],d.sp)
        pairs = closure(z[0],d.sp,stats["cross_pairs"])
        for r in d.refs:
            grouped,explicit = Outcome(r,groups=z[0]),Outcome(r,pairs=pairs)
            if not np.array_equal(grouped.pred,explicit.pred) or grouped.fp!=explicit.fp:
                raise ValueError("Different closure")
    with timed(clock,"blocks"):
        matrix = fill(z[0],z[3],z[5],*get_hits(d))
    with timed(clock,"audit"):
        table(dest/"ambiguity.tsv",[entry for ref in d.refs for entry in inspect(ref,z[0],d.sp,z,matrix)])
    write(dest/"verified.json",dict(dataset=d.name,job=os.environ["SLURM_JOB_ID"],clock=clock,stats=stats,
         code=digest(__file__),files={"ambiguity.tsv":digest(dest/"ambiguity.tsv")}))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1])
