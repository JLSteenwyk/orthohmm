"""R996. Explicit walk checker, independent of the neighborhood bit tests."""
import numpy as np
from numba import njit

from donor_pruning import blocks


@njit
def walk(x,y,sp,lca,link,edges,offset,neighbors):
    # Check x-y-z, x-y-z-w, w-x-y-z. Other edges must have weight at least
    # 'edges' (1: present, 2: mandatory); absent edges must have weight 0.
    triple,path = False,False
    for j in range(offset[y],offset[y+1]):
        z = neighbors[j]
        if link[y,z]<edges or z==x or link[x,z]:
            continue
        a,b,c = sp[x],sp[y],sp[z]
        if lca[a,b]!=lca[b,c] or lca[a,b]==lca[a,c]:
            triple = True
        if not path:
            for k in range(offset[z],offset[z+1]):
                w = neighbors[k]
                if link[z,w]>=edges and not link[x,w] and not link[y,w]:
                    path = True
                    break
        if not path:
            for k in range(offset[x],offset[x+1]):
                w = neighbors[k]
                if link[x,w]>=edges and not link[y,w] and not link[z,w]:
                    path = True
                    break
        if path and triple:
            return 3
    return int(path)+2*int(triple)


@njit
def audit(sp,lca,old,offers,tier):
    n = len(sp)
    fixed = np.zeros((n,n),np.int8)
    for x,y in old:
        fixed[x,y] = fixed[y,x] = 2
    for x,y in offers:
        if fixed[x,y] or x==y:
            raise ValueError("Duplicate edge")
        fixed[x,y] = fixed[y,x] = 1
    # Store both directions. Deletion invalidates a link but not this index.
    neighbors = np.empty(2*(len(old)+len(offers)),np.int32)
    offset = np.zeros(n+1,np.int64)
    m = 0
    for x in range(n):
        for y in range(n):
            if fixed[x,y]:
                neighbors[m] = y
                m += 1
        offset[x+1] = m
    if m!=len(neighbors):
        raise ValueError("Duplicate mandatory edge")
    step = np.zeros((3,len(offers)),np.int32)
    cause = np.zeros((3,len(offers)),np.int8)
    flags = np.zeros(len(offers),np.int8)
    for model in range(3):
        link = fixed.copy()
        threshold = 2 if not model else 1
        if model:
            for j,(x,y) in enumerate(offers):
                if step[0,j]:
                    link[x,y] = link[y,x] = 0
                    step[model,j] = -1
        round_id = 0
        while True:
            rank = 4
            round_id += 1
            for j,(x,y) in enumerate(offers):
                if step[model,j]:
                    continue
                first = walk(x,y,sp,lca,link,threshold,offset,neighbors)
                second = walk(y,x,sp,lca,link,threshold,offset,neighbors)
                flags[j] = first | second
                if flags[j]:
                    rank = min(rank,tier[j])
            if rank==4:
                break
            for j,(x,y) in enumerate(offers):
                if step[model,j] or not flags[j] or (model==2 and tier[j]>rank):
                    continue
                step[model,j] = round_id
                cause[model,j] = flags[j]
                link[x,y] = link[y,x] = 0
    return step,cause


def replay(a,sp,lca,slots,tiers):
    steps = np.full((3,len(slots)),-2,np.int32)
    reasons = np.zeros(steps.shape,np.int8)
    for genes,old,index,new in blocks(a,slots):
        # Reverse the order and orientation to test independence from iteration order.
        j = index[::-1]
        expected = audit(sp[genes],lca,np.ascontiguousarray(old[::-1,::-1]),
                         np.ascontiguousarray(new[::-1,::-1]),tiers[j])
        steps[:,j],reasons[:,j] = expected
    if np.any(steps<-1):
        raise ValueError("Unvisited offer")
    return steps,reasons
