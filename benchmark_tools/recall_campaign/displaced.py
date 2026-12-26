"""Research-only off-axis seed evidence and sparse, second-pass HMM routing."""
from functools import partial
import sys
from unittest.mock import patch
import numpy as np
from numba import njit

from orthohmm import orthohmm
from orthohmm.search import engine,secondary

PRIMARY=engine.search_species_pair_indexed
SCORE=engine._score_candidates
THRESHOLD=1.e-4


@njit(cache=True)
def word(seq,i):
    v=0
    for j in range(i,i+4):
        letter=seq[j]
        if letter>=20:
            return -1
        v=v*20+int(letter)
    return v


@njit(cache=True)
def choose(shift,side,cycle):
    # Slopes are normalized by sequence lengths. A single target offset
    # must explain all seeds in the selected window within +/-12 residues.
    order=np.argsort(shift)
    best=0
    estimate=0
    lo=0
    left=0
    for hi in range(len(order)):
        left+=side[order[hi]]
        while shift[order[hi]]-shift[order[lo]]>24:
            left-=side[order[lo]]
            lo+=1
        count=hi-lo+1
        if count<4 or (cycle and (left<2 or count-left<2)):
            continue
        center=shift[order[(hi+lo)//2]]
        center=min(shift[order[lo]]+12,max(shift[order[hi]]-12,center))
        if count>best or (count==best and center<estimate):
            best,estimate=count,center
    return estimate


@njit(cache=True)
def nominate(query,qo,ql,target,to,tl,columns,offsets,weak,cycle):
    shifts=np.zeros(len(columns),np.int32)
    lookup=np.full(20**4,-1,np.int32)
    seen=np.full(20**4,-1,np.int32)
    qkeys=np.empty(int(ql.max()),np.int32)
    keys=np.empty(len(qkeys),np.int32)
    disp=np.empty(len(qkeys),np.int32)
    sides=np.empty(len(qkeys),np.int32)
    for q in range(len(ql)):
        n=ql[q]
        first,end=offsets[q],offsets[q+1]
        if n<4 or first==end:
            continue
        size=0
        for i in range(n-3):
            k=word(query,qo[q]+i)
            if k<0:
                continue
            if lookup[k]==-1:
                qkeys[size]=k
                size+=1
                lookup[k]=i
            else:
                lookup[k]=-2
        for p in range(first,end):
            if not weak[p]:
                continue
            t=columns[p]
            m=tl[t]
            if m<=64 or 4*min(m,n)<3*max(m,n):
                continue
            count=0
            for j in range(m-3):
                k=word(target,to[t]+j)
                if k<0 or lookup[k]<0:
                    continue
                if seen[k]==-1:
                    keys[count]=k
                    seen[k]=j
                    count+=1
                else:
                    seen[k]=-2
            a=0
            for slot in range(count):
                k=keys[slot]
                j=seen[k]
                seen[k]=-1
                if j<0:
                    continue
                i=lookup[k]
                diff=j-((np.int64(i)*m+n//2)//n)
                if abs(diff)<=64:
                    continue
                disp[a]=diff%m
                sides[a]=int(diff<0)
                a+=1
            if a>=4:
                shifts[p]=choose(disp[:a],sides[:a],cycle)
        for i in range(size):
            lookup[qkeys[i]]=-1
    return shifts


@njit(cache=True)
def roll(flat,offsets,lengths,target,shifts):
    length=np.int64(0)
    for col in target:
        length+=lengths[col]
    result=np.empty(length,np.uint8)
    start=np.int64(0)
    for i,t in enumerate(target):
        n=lengths[t]
        off=offsets[t]
        d=shifts[i]
        if d<0 or d>=n:
            raise ValueError("Unexpected phase")
        result[start:start+n-d]=flat[off+d:off+n]
        result[start+n-d:start+n]=flat[off:off+d]
        start+=n
    return result


def evaluate(query,target,ids,offsets,matrix,bg,lam,k,band,cpu,*,cycle,stats):
    if band!=64 or stats:
        raise ValueError("Non-primary score request")
    original=SCORE(query,target,ids,offsets,matrix,bg,lam,k,band,cpu,use_gpu=False)
    n=original.candidate_count
    if n!=len(ids):
        raise ValueError("Different original order")
    stats.append(0)
    if not n:
        return original
    weak=original.evalues>=THRESHOLD
    shift=nominate(query.flat_sequences,query.offsets,query.lengths,
                   target.flat_sequences,target.offsets,target.lengths,
                   ids,offsets,weak,cycle)
    take=np.flatnonzero(shift>0)
    stats[0]=len(take)
    if not len(take):
        return original
    if not np.all(weak[take]):
        raise ValueError("Would alter significant candidates")
    q=original.query_indices[take]
    t=original.target_indices[take]
    active,count=np.unique(q,return_counts=True)
    sizes=query.lengths[active]
    qbatch=engine.SpeciesSequences("q",range(len(active)),secondary._gather(
              query.flat_sequences,query.offsets[active],sizes),sizes.cumsum(dtype=np.int64)-sizes,sizes)
    if cycle:
        lens=target.lengths[t]
        seq=roll(target.flat_sequences,target.offsets,target.lengths,t,shift[take])
        tbatch=engine.SpeciesSequences("t",range(len(t)),seq,lens.cumsum(dtype=np.int64)-lens,lens)
        cols=np.arange(len(t),dtype=np.int32)
        sizes=np.full(len(t),target.lengths.sum(),np.int64)
        width,penalty=64,lens.astype(float)+1.
    else:
        tbatch,cols,sizes=target,t,None
        width,penalty=192,2.
    repeat=SCORE(qbatch,tbatch,cols,np.r_[0,count.cumsum(dtype=np.int64)],matrix,bg,lam,k,
                 width,cpu,use_gpu=False,database_sizes=sizes)
    if (not np.array_equal(active[repeat.query_indices],q) or
            not np.array_equal(repeat.target_indices,cols) or not np.isfinite(repeat.scores).all()):
        raise ValueError("Misaligned second pass")
    corrected=penalty*repeat.evalues
    passed=corrected<THRESHOLD
    original.scores[take[passed]]=repeat.scores[passed]
    original.evalues[take[passed]]=corrected[passed]
    return original


def search(query,target,*args,cycle,**options):
    stats=[]
    with patch.object(engine,"_score_candidates",partial(evaluate,cycle=cycle,stats=stats)):
        result=PRIMARY(query,target,*args,**options)
    if not stats and result.candidate_count:
        raise ValueError("Primary search bypassed")
    print(f"PROBE_PAIR {query.species_file} {target.species_file} {result.candidate_count} {sum(stats)}",flush=True)
    return result


def run(cycle):
    engine.search_species_pair_indexed=partial(search,cycle=cycle)
    orthohmm.main(sys.argv[1:])
