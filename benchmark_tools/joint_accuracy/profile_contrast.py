"""J021. Center HMM evidence within each available third species, without labels."""
import numpy as np
from numba import njit

import ancestry_propose as assignment
import remote_dense as dense


FLOOR = .02
PROFILE = ("copy_min","copy_max","copy_fraction","duplicated_fraction",
           "winner_gap_low","winner_gap_high","alignment_margin","swap_margin",
           "alignment_strength","swap_strength","context_offset","context_dispersion",
           "context_span","joint_best","individual_best","paired_evidence",
           "spread_average","spread_peak","opposite_average","opposite_peak",
           "variation_average","variation_peak","best_gap_average","best_gap_peak")
FIELDS = {m:seq+PROFILE for m,seq in dense.FIELDS.items()}


@njit(cache=True)
def _competition(s,l,genes,start,sp,x,y,row):
    i,j = sp[x],sp[y]
    nx,ny = start[i+1]-start[i],start[j+1]-start[j]
    row[0] = min(nx,ny)
    row[1] = max(nx,ny)
    # Alternative pairs on the SAME species split. The two assignments
    # have identical focal sequences, so a constant per-gene effect
    # cancels from the log-product margin, except at the floor.
    a = b = -1.
    aligned = swapped = align_peak = swap_peak = 0.
    for k in range(start[i],start[i+1]):
        u = genes[k]
        if u==x:
            continue
        a = max(a,s[u,y])
        for p in range(start[j],start[j+1]):
            v = genes[p]
            if v==y:
                continue
            margin = (l[x,y]+l[u,v])-(l[x,v]+l[u,y])
            aligned = max(aligned,margin)
            swapped = max(swapped,-margin)
            align_peak = max(align_peak,min(s[x,y],s[u,v])-max(s[x,v],s[u,y]))
            swap_peak = max(swap_peak,min(s[x,v],s[u,y])-max(s[x,y],s[u,v]))
    for p in range(start[j],start[j+1]):
        v = genes[p]
        if v!=y:
            b = max(b,s[x,v])
    if max(a,b)>=0.:
        row[4] = s[x,y]-max(a,b)
    if min(a,b)>=0.:
        row[5] = s[x,y]-min(a,b)
        row[6],row[7] = aligned,swapped
        row[8],row[9] = align_peak,swap_peak


@njit(cache=True)
def _witnesses(s,l,genes,start,sp,x,y,row):
    represented = repeated = present = 0
    mid = square = closest = strongest = 0.
    smallest = 10.
    largest = -10.
    span = peak = opposite = maxopp = variation = maxvar = regret = maxreg = 0.
    for t in range(len(start)-1):
        if t==sp[x] or t==sp[y]:
            continue
        lo,hi = start[t],start[t+1]
        if lo==hi:
            continue
        represented+=1
        xmin = 10.
        xmax = -10.
        u = v = total_x = total_y = 0.
        for k in range(lo,hi):
            z = genes[k]
            ratio = l[x,z]-l[y,z]
            xmin = min(xmin,ratio)
            xmax = max(xmax,ratio)
            u = max(u,s[x,z])
            v = max(v,s[y,z])
            total_x+=s[x,z]
            total_y+=s[y,z]
        delta = np.log(u)-np.log(v)
        mid+=delta
        square+=delta*delta
        smallest = min(smallest,delta)
        largest = max(largest,delta)
        closest+=min(u,v)
        strongest+=max(u,v)
        present+=int(min(u,v)>FLOOR)
        if hi-lo<2:
            continue
        repeated+=1
        distance = 0.
        gap = 1.
        for k in range(lo,hi):
            z = genes[k]
            distance+=abs(s[x,z]/total_x-s[y,z]/total_y)
            gap = min(gap,max(1.-s[x,z]/u,1.-s[y,z]/v))
        distance*=.5
        spread = xmax-xmin
        reversal = max(0.,min(-xmin,xmax))
        span+=spread
        peak = max(peak,spread)
        opposite+=reversal
        maxopp = max(maxopp,reversal)
        variation+=distance
        maxvar = max(maxvar,distance)
        regret+=gap
        maxreg = max(maxreg,gap)
    row[2] = represented/max(1,len(start)-3)
    row[3] = repeated/max(1,represented)
    if represented:
        row[10] = abs(mid)/represented
        row[11] = np.sqrt(max(0.,square/represented-(mid/represented)**2))
        row[12] = largest-smallest
        row[13] = closest/represented
        row[14] = strongest/represented
        row[15] = present/represented
    if repeated:
        row[16],row[17] = span/repeated,peak
        row[18],row[19] = opposite/repeated,maxopp
        row[20],row[21] = variation/repeated,maxvar
        row[22],row[23] = regret/repeated,maxreg


@njit(cache=True)
def _matrix(s,sp,genes,start,a,b):
    l = np.log(s)
    out = np.full((len(a),len(PROFILE)),-1.,np.float32)
    for i in range(len(a)):
        _competition(s,l,genes,start,sp,a[i],b[i],out[i])
        _witnesses(s,l,genes,start,sp,a[i],b[i],out[i])
    return out


def block(sp,x,y,values):
    n = len(sp)
    size = np.bincount(sp)
    if (not n or n>dense.graph.LIMIT or len(values)!=len(x) or len(x)!=len(y)
            or len(x)*2!=n*n-size@size or (sp[x]==sp[y]).any()
            or not np.isfinite(values).all() or np.any((values>1)|((values<0)&(values!=-1)))):
        raise ValueError("Incomplete or invalid HMM context")
    s = np.full((n,n),FLOOR)
    s[x,y] = s[y,x] = np.maximum(FLOOR,values.astype(np.float64))
    order = np.argsort(sp,kind="stable")
    return _matrix(s,sp,order,np.r_[0,size.cumsum()],x,y)


def contrasts(mode,sp,blocks,z,check=False):
    fields = dense.FIELDS[mode]
    if z.shape[1]!=len(fields):
        raise ValueError("Unexpected HMM fields")
    scores = z[:,fields.index("self_relative")]
    result = np.full((len(z),len(PROFILE)),np.nan,np.float32)
    for b in blocks:
        sub = b.index
        computed = block(sp[b.members],b.x,b.y,scores[sub])
        if check and not np.array_equal(computed,block(sp[b.members],b.y,b.x,scores[sub])):
            raise ValueError("Pair order changed contrast")
        result[sub] = computed
    if not np.isfinite(result).all():
        raise ValueError("Missing or invalid contrast")
    return result


def augment(d,check=False):
    blocks = assignment.prepare(d,"linked")
    return np.column_stack((d.z,contrasts(d.mode,d.sp,blocks,d.z,check)))
