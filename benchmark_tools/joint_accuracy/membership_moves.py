"""J038. Steepest single-gene correction under the original cross-taxon objective."""
import numpy as np
from numba import njit

import ancestry_propose as assignment


@njit(cache=True)
def _representatives(labels):
    n = len(labels)
    first = np.full(n,n,np.int32)
    for i in range(n):
        k = labels[i]
        first[k] = min(i,first[k])
    return first[labels]


@njit(cache=True)
def _objective(w,g):
    value = 0
    for i in range(len(g)):
        for j in range(i):
            if g[i]==g[j]:
                value+=w[i,j]
    return value


@njit(cache=True)
def climb(w,start):
    n = len(w)
    label = start.copy()
    totals = np.zeros_like(w)
    size = np.zeros(n,np.int32)
    ids = np.zeros(n,np.int32)
    for i in range(n):
        if label[i]<0 or label[i]>=n:
            raise ValueError("Label outside scope")
        size[label[i]]+=1
        ids[label[i]]+=i
        for j in range(n):
            totals[j,label[i]]+=w[j,i]
    origin = _objective(w,label)
    value = origin
    steps = 0
    while True:
        empty = -1
        for k in range(n):
            if not size[k]:
                empty = k
                break
        gain = 0
        locus = target = -1
        tie = False
        for i in range(n):
            src = label[i]
            for k in range(n):
                if k==src:
                    continue
                if size[k]==0:
                    # Opening one singleton. Splitting a doubleton from
                    # either side describes exactly the same partition.
                    if k!=empty or size[src]==1 or (size[src]==2 and 2*i>ids[src]):
                        continue
                elif size[src]==size[k]==1 and src>k:
                    # Merging two singletons also occurs in both directions.
                    continue
                v = totals[i,k]-totals[i,src]
                if v>gain:
                    gain,locus,target,tie = v,i,k,False
                elif v==gain and v>0:
                    tie = True
        if tie:
            return _representatives(start),origin,False,steps
        if not gain:
            break
        prev = label[locus]
        for j in range(n):
            totals[j,prev]-=w[j,locus]
            totals[j,target]+=w[j,locus]
        size[prev]-=1
        size[target]+=1
        ids[prev]-=locus
        ids[target]+=locus
        label[locus] = target
        value+=gain
        steps+=1
    roots = _representatives(label)
    if _objective(w,roots)!=value or (steps>0)!=(value>origin):
        raise ValueError("Inconsistent local gain")
    return roots,value,True,steps


@njit(cache=True)
def solution(w,sp,original):
    prior = _representatives(original)
    base = _objective(w,prior)
    a,s,ok,m = climb(w,prior)
    greedy,unique = assignment.opt.sequence(w,sp)
    if not ok or not unique:
        return prior,False,0,m,0
    b,t,ok,k = climb(w,greedy)
    if not ok or (s==t and np.any(a!=b) and s>base):
        return prior,False,0,m,k
    if max(s,t)<=base:
        return prior,True,0,m,k
    if s>=t:
        return a,True,s-base,m,k
    return b,True,t-base,m,k


def propose(d,blocks,p,t,b):
    if d.mode!="seq" or not np.array_equal(d.called,d.group[d.tasks.x]==d.group[d.tasks.y]):
        raise ValueError("Relocation only applies to group membership")
    w = assignment.opt.affinity(p,d.called,t,b)
    labels = d.group.copy()
    events = np.full(len(w),-2,np.int32)
    changes = ambiguous = gain = from_prior = from_greedy = 0
    for block in blocks:
        nodes,idx,x,y = block.members,block.index,block.x,block.y
        mat = np.zeros((len(nodes),len(nodes)),np.int64)
        mat[x,y] = mat[y,x] = w[idx]
        _,initial = np.unique(d.group[nodes],return_inverse=True)
        parts,unique,delta,s,k = solution(mat,d.sp[nodes],initial.astype(np.int32))
        from_prior+=s
        from_greedy+=k
        if not unique:
            ambiguous+=1
            continue
        if not delta:
            continue
        new = parts[x]==parts[y]
        old = d.called[idx]
        if delta<0 or delta!=int(w[idx[new]].sum()-w[idx[old]].sum()):
            raise ValueError("Net affinity mismatch")
        gain+=delta
        changes+=1
        labels[nodes] = len(labels)+nodes[parts]
        events[idx] = np.where(new,0,-1)
    result = assignment.Proposal(labels,events,changes,ambiguous,0,gain/assignment.opt.SCALE)
    return result,from_prior,from_greedy
