"""R950. Separate ranking, triplet medians and graph traversal for the R949 reader."""
from itertools import combinations

import numpy as np
from numba import njit

from donor_pruning import blocks
from leader_probe import rank_slice


def rebuild(sp,batches,stride=16384):
    """Bucket-sort into bounded query slices; no dense-best update or in-place reciprocation."""
    n = len(sp)
    k = int(sp.max())+1
    q,t,w = (np.concatenate(x) for x in zip(*batches,strict=True))
    if np.any(w<=0) or not np.isfinite(w).all() or min(q.min(),t.min())<0 or max(q.max(),t.max())>=n:
        raise ValueError("Invalid observations")
    order = np.argsort(q,kind="stable")
    edges = np.searchsorted(q[order],np.arange(0,n+stride,stride))
    leader = np.full((n,k),-1,np.int32)
    ties = unique = 0
    for lo,hi in zip(edges[:-1],edges[1:]):
        idx = order[lo:hi]
        x,y,best,runner,dups = rank_slice(n,sp,q[idx],t[idx],w[idx])
        if dups:
            raise ValueError("Duplicate directed hit")
        cross = sp[x]!=sp[y]
        solo = cross & (best>runner)
        ties += int(cross.sum()-solo.sum())
        unique += int(solo.sum())
        leader[x[solo],sp[y[solo]]] = y[solo]
    mutual = np.full_like(leader,-1)
    for j in range(k):
        source = np.flatnonzero(leader[:,j]>=0)
        targets = leader[source,j]
        include = leader[targets,sp[source]]==source
        mutual[source[include],j] = targets[include]
    return mutual,ties,unique


def independent(code,sp,lca,top):
    """A third species attaches at the median of three leaves."""
    x,y = divmod(int(code),len(sp))
    a,b = sp[x],sp[y]
    if top[x,b]!=y or top[y,a]!=x:
        raise ValueError("Not reciprocal")
    both = (top[x]>=0)&(top[y]>=0)
    equal = top[x]==top[y]
    hits = np.flatnonzero(both & equal)
    # The guide is postordered. The deepest of the three pairwise
    # common ancestors is the unrooted branching point.
    loc = {t:min(lca[a,b],lca[a,t],lca[b,t]) for t in hits}
    level = max((1+int(loc[p]!=loc[q]) for p,q in combinations(hits,2)
                 if top[top[x,p],q]==top[y,q]),default=0)
    return len(hits),int((both & ~equal).sum()),len(set(loc.values())),level


def find(sp,lca,top,slots):
    x,y = np.divmod(slots,len(sp))
    direct = slots[(top[x,sp[y]]==y)&(top[y,sp[x]]==x)]
    info = np.array([independent(c,sp,lca,top) for c in direct],np.int32).reshape(-1,4)
    masks = [np.ones(len(info),bool),info[:,1]==0]
    masks.append(masks[1] & (info[:,0]>=1))
    masks.append(masks[2] & (info[:,3]==2))
    return info,{r:direct[m] for r,m in zip(("direct","clear","one","quartet"),masks,strict=True)}


@njit
def reject(link,sp,lca,x,y):
    # Check every chain x-y-z. A fourth vertex may extend this path
    # either at x (middle edge x-y) or at z (outer edge x-y).
    for z in range(len(sp)):
        if x==z or not link[y,z] or link[x,z]:
            continue
        a,b,c = sp[x],sp[y],sp[z]
        if lca[a,b]!=lca[b,c] or lca[a,c]==lca[a,b]:
            return True
        for w in range(len(sp)):
            if w!=y and not link[y,w] and link[x,w]!=link[z,w]:
                return True
    return False


@njit
def trim(sp,lca,old,new):
    link = np.zeros((len(sp),len(sp)),np.bool_)
    for edges in (old,new):
        for i in range(len(edges)):
            a,b = edges[i]
            link[a,b]=link[b,a]=True
    chosen = np.ones(len(new),np.bool_)
    while True:
        draft = chosen.copy()
        for i in range(len(new)):
            if chosen[i]:
                x,y = new[i]
                if reject(link,sp,lca,x,y) or reject(link,sp,lca,y,x):
                    draft[i]=False
        if np.all(draft==chosen):
            return chosen
        for i in range(len(new)):
            if draft[i]!=chosen[i]:
                x,y = new[i]
                link[x,y]=link[y,x]=False
        chosen = draft


def reconstruct(a,sp,lca,subsets):
    final = dict(subsets)
    for k,extra in subsets.items():
        chosen = np.full(len(extra),-1,np.int8)
        for genes,old,index,new in blocks(a,extra):
            chosen[index] = trim(sp[genes],lca,np.ascontiguousarray(old),np.ascontiguousarray(new))
        if (chosen<0).any():
            raise ValueError("Missing support")
        final["pruned_"+k] = extra[chosen==1]
    return final
