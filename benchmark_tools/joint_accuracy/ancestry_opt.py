"""J009. Signed affinity and phylogenetically constrained lineage assignments."""
import numpy as np
from numba import njit


SCALE = 10**9
EXACT = 10
T = (.35,.5,.65,.8,.95)
B = (0.,.15)


def affinity(p,prior,t,b):
    if (p.shape!=prior.shape or not np.isfinite(p).all() or (p<0).any() or
            (p>1).any() or prior.dtype!=np.bool_ or not (0<t<1 and 0<=b<1)):
        raise ValueError("Invalid affinity inputs")
    return np.rint(SCALE*(p-t+np.where(prior,b,-b))).astype(np.int64)


@njit(cache=True)
def _exact(w,left):
    """Exact local cross-side partition. Reject ambiguous positive optima."""
    n = len(w)
    if n>EXACT or not 0<left<n:
        raise ValueError("Not a small binary split")
    maxcode = 1<<n
    both = (1<<left)-1
    # The score for a block is the sum of affinities across the split.
    block = np.zeros(maxcode,np.int64)
    low_index = np.zeros(maxcode,np.int32)
    for i in range(n):
        low_index[1<<i] = i
    for mask in range(1,maxcode):
        bit = mask&-mask
        other = mask^bit
        i = low_index[bit]
        total = block[other]
        if i<left:
            for j in range(left,n):
                if other&(1<<j):
                    total+=w[i,j]
        block[mask] = total
    best = np.zeros(maxcode,np.int64)
    take = np.zeros(maxcode,np.int32)
    tie = np.zeros(maxcode,np.bool_)
    for mask in range(1,maxcode):
        bit = mask&-mask
        rest = mask^bit
        best[mask] = best[rest]
        take[mask] = bit
        tie[mask] = tie[rest]
        if not ((mask&both) and (mask&~both)):
            continue
        # Fix the least bit in the next block: count each partition once.
        sub = rest
        while sub:
            group = bit|sub
            if block[group]>0:
                remaining = mask^group
                score = block[group]+best[remaining]
                if score>best[mask]:
                    best[mask],take[mask],tie[mask] = score,group,tie[remaining]
                elif score==best[mask]:
                    tie[mask] = True
            sub = (sub-1)&rest
    labels = np.arange(n,dtype=np.int32)
    if tie[-1]:
        return labels,False
    mask = maxcode-1
    while mask:
        group = take[mask]
        rep = low_index[group&-group]
        for i in range(n):
            if group&(1<<i):
                labels[i] = rep
        mask^=group
    return labels,True


@njit(cache=True)
def _leader(parents,x):
    while parents[x]!=x:
        parents[x] = parents[parents[x]]
        x = parents[x]
    return x


@njit(cache=True)
def _join(parents,x,y):
    i,j = _leader(parents,x),_leader(parents,y)
    parents[max(i,j)] = min(i,j)


@njit(cache=True)
def _tidy(parents):
    for i in range(len(parents)):
        parents[i] = _leader(parents,i)


@njit(cache=True)
def _greedy(w,counts,average):
    """Maximum positive mean (Seq) or total (large Phy). No label tie-break."""
    n = len(w)
    labels = np.arange(n,dtype=np.int32)
    direct = labels.copy()
    for i in range(n):
        for j in range(i):
            if w[i,j]>0:
                _join(direct,i,j)
    _tidy(direct)
    conflict = False
    for i in range(n):
        for j in range(i):
            if w[i,j]<0 and direct[i]==direct[j]:
                conflict = True
    if not conflict:
        return direct,True
    scores = w.copy()
    sizes = counts.copy()
    while True:
        num,den = 0,1
        for i in range(n):
            if labels[i]!=i:
                continue
            for j in range(i):
                if labels[j]!=j or scores[i,j]<=0:
                    continue
                v = sizes[i,j] if average else 1
                if scores[i,j]*den>num*v:
                    num,den = scores[i,j],v
        if not num:
            return labels,True
        together = labels.copy()
        for i in range(n):
            if labels[i]!=i:
                continue
            for j in range(i):
                if labels[j]==j and scores[i,j]>0:
                    v = sizes[i,j] if average else 1
                    if scores[i,j]*den==num*v:
                        _join(together,i,j)
        _tidy(together)
        for i in range(n):
            if labels[i]!=i:
                continue
            for j in range(i):
                if labels[j]!=j or together[i]!=together[j] or not sizes[i,j]:
                    continue
                v = sizes[i,j] if average else 1
                if scores[i,j]*den!=num*v:
                    return labels,False
        for i in range(n):
            if labels[i]!=i or together[i]==i:
                continue
            a = together[i]
            for j in range(n):
                if together[j]==a or labels[j]!=j:
                    continue
                scores[a,j]+=scores[i,j]
                scores[j,a] = scores[a,j]
                sizes[a,j]+=sizes[i,j]
                sizes[j,a] = sizes[a,j]
            labels[i] = a
        labels = together


@njit(cache=True)
def sequence(w,sp):
    n = len(w)
    counts = np.zeros((n,n),np.int64)
    for i in range(n):
        for j in range(n):
            counts[i,j] = int(sp[i]!=sp[j])
    return _greedy(w,counts,True)


@njit(cache=True)
def _assign(w,genes,units,n,left):
    m = len(genes)
    totals = np.zeros((n,n),np.int64)
    counts = np.zeros((n,n),np.int64)
    for i in range(m):
        a = units[genes[i]]
        if a>=left:
            continue
        for j in range(m):
            b = units[genes[j]]
            if b<left:
                continue
            totals[a,b]+=w[genes[i],genes[j]]
            totals[b,a] = totals[a,b]
            counts[a,b]+=1
            counts[b,a] = counts[a,b]
    if n<=EXACT:
        return _exact(totals,left)
    return _greedy(totals,counts,False)


@njit(cache=True)
def phylogeny(w,sp,left,right):
    """Return founding lineages and the guide node witnessing each orthology."""
    n = len(w)
    taxa = len(left)+1
    if (len(right)!=len(left) or taxa<2 or len(sp)!=n or
            np.any(sp<0) or np.any(sp>=taxa)):
        raise ValueError("Guide leaves do not cover the observations")
    used = np.zeros(2*taxa-2,np.bool_)
    for k in range(len(left)):
        for child in (left[k],right[k]):
            if child<0 or child>=taxa+k or used[child]:
                raise ValueError("Guide is not a binary postorder")
            used[child] = True
    branch = sp.copy()
    label = np.arange(n,dtype=np.int32)
    events = np.full((n,n),-1,np.int32)
    index = np.empty(n,np.int32)
    units = np.empty(n,np.int32)
    reps = np.empty(n,np.int32)
    large = 0
    for k in range(len(left)):
        a,b,node = left[k],right[k],taxa+k
        genes = np.flatnonzero((branch==a)|(branch==b))
        if not len(genes):
            continue
        index.fill(-1)
        size,offset = 0,0
        for side in (a,b):
            for gene in genes:
                if branch[gene]!=side:
                    continue
                v = label[gene]
                if index[v]<0:
                    index[v] = size
                    reps[size] = v
                    size+=1
                units[gene] = index[v]
            if side==a:
                offset = size
        if offset>0 and size>offset:
            large+=int(size>EXACT)
            join,unique = _assign(w,genes,units,size,offset)
            if not unique:
                return label,events,False,large
            for gene in genes:
                label[gene] = reps[join[units[gene]]]
            for i in range(len(genes)):
                x = genes[i]
                for j in range(i):
                    y = genes[j]
                    if branch[x]!=branch[y] and label[x]==label[y]:
                        events[x,y],events[y,x] = node,node
        for gene in genes:
            branch[gene] = node
    if np.any(branch!=2*taxa-2):
        raise ValueError("Guide traversal incomplete")
    return label,events,True,large
