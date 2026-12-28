"""R1001. Check propagation by direct path traversal and vetoes by disjoint sets."""
import numpy as np
from numba import njit

from donor_pruning import blocks


@njit
def required(x,y,active,upper,old,sp,lca):
    # x-y is the only absent edge considered available. Its orientation
    # matters for the path with x as the second (not first) vertex.
    result = 0
    for a in range(len(sp)):
        if not active[x,a]:
            continue
        if active[y,a]:
            p,q,r = sp[x],sp[a],sp[y]
            if (not (old[x,a] and old[y,a]) and
                    (lca[p,q]!=lca[r,q] or lca[p,r]==lca[p,q])):
                result |= 1
            for b in range(len(sp)):
                if active[x,b] and not upper[a,b] and not upper[b,y]:
                    result |= 4
                    break
        elif not upper[y,a] and not result&2:
            for b in range(len(sp)):
                if active[a,b] and active[b,y] and not upper[x,b]:
                    result |= 2
                    break
    return result


@njit
def invalid(x,y,active,sp,lca):
    for z in range(len(sp)):
        if z==x or active[x,z] or not active[y,z]:
            continue
        a,b,c = sp[x],sp[y],sp[z]
        if lca[a,b]!=lca[b,c] or lca[a,c]==lca[a,b]:
            raise ValueError("Open guide conflict")
        for w in range(len(sp)):
            if w!=y and not active[y,w] and active[z,w]!=active[x,w]:
                return True
    return False


@njit
def verify(sp,lca,before,edges,seeds,opposed):
    n = len(sp)
    old = np.zeros((n,n),np.bool_)
    for a,b in before:
        old[a,b] = old[b,a] = True
    upper = old.copy()
    active = old.copy()
    step = np.full(len(edges),-1,np.int32)
    reason = np.zeros(len(edges),np.int8)
    for i,(x,y) in enumerate(edges):
        upper[x,y] = upper[y,x] = True
        if seeds[i]:
            step[i] = 0
            active[x,y] = active[y,x] = True
    count = 0
    while True:
        count += 1
        change = False
        for j,(x,y) in enumerate(edges):
            if step[j]>=0:
                continue
            a = required(x,y,active,upper,old,sp,lca)
            b = required(y,x,active,upper,old,sp,lca)
            if a|b:
                change = True
                step[j] = count
                reason[j] = a|b
        if not change:
            break
        for j,(x,y) in enumerate(edges):
            if step[j]==count:
                active[x,y] = active[y,x] = True
    labels = np.arange(n)
    for x in range(n):
        for y in range(x):
            if not active[x,y]:
                continue
            a,b = x,y
            while labels[a]!=a:
                a = labels[a]
            while labels[b]!=b:
                b = labels[b]
            labels[max(a,b)] = min(a,b)
    for x in range(n):
        labels[x] = labels[labels[x]]
    flags = np.zeros(n,np.int8)
    for j,(x,y) in enumerate(edges):
        if step[j]>=0:
            if invalid(x,y,active,sp,lca) or invalid(y,x,active,sp,lca):
                flags[labels[x]] |= 1
            if opposed[j]:
                flags[labels[x]] |= 2
    veto = np.zeros(len(edges),np.int8)
    for j,(x,y) in enumerate(edges):
        if step[j]>=0:
            veto[j] = flags[labels[x]]
    return step,reason,veto


def replay(a,sp,lca,keys,seeds,conflict):
    step = np.full(seeds.shape,-2,np.int32)
    cause = np.zeros(seeds.shape,np.int8)
    veto = np.zeros_like(cause)
    for genes,old,index,new in blocks(a,keys):
        order = index[::-1]
        fixed = np.ascontiguousarray(old[::-1,::-1])
        choices = np.ascontiguousarray(new[::-1,::-1])
        for j in range(2,-1,-1):
            result = verify(sp[genes],lca,fixed,choices,seeds[j,order],conflict[order])
            step[j,order],cause[j,order],veto[j,order] = result
    if np.any(step<-1):
        raise ValueError("Missing edges")
    return step,cause,veto
