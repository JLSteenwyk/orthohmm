"""R269. Missing corners of cross-clade orthology blocks; no reference information."""
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components

CAP = 600
FEATURES = [
    ("key","i8"),("lca","i4"),("seed","?"),("paths","i4"),
    ("clean_paths","i4"),("separate","?"),("possible","i4"),("density","f8"),
    ("rows","i4"),("columns","i4"),("old","i4"),("size","i4")
]


def binary_cuts(lca,n):
    """Return species side signs for binary LCAs. Unresolved nodes abstain."""
    out = np.zeros((len(lca),n),np.int8)
    for i in range(n,len(lca)):
        taxa = np.flatnonzero(lca[i,:n]==i)
        if not len(taxa):
            raise ValueError("Empty internal node")
        side = lca[taxa[0],taxa]==i
        latter = taxa[side]
        if len(latter) and not np.any(lca[np.ix_(latter,latter)]==i):
            out[i,taxa] = np.where(side,1,-1)
    return out


def pack(a,b,n):
    return np.minimum(a,b).astype(np.int64)*n+np.maximum(a,b)


def paths(present,old):
    # Simple three-edge witnesses, discounting backtracks along a seed edge.
    a = np.asarray(present,np.int32)
    dx,dy = a.sum(axis=1),a.sum(axis=0)
    possible = (dx[:,None]-a)*(dy[None,:]-a)
    total = (a @ a.T @ a)-a*(dx[:,None]+dy[None,:]-1)
    b = np.asarray(old,np.int32)
    clean = (b @ b.T @ b)*(1-b)
    if np.any(total<0) or np.any(total>possible) or np.any(clean>total):
        raise ValueError("Invalid witness counts")
    return total,clean,possible


def separate(old,rows,cols,a,b,sp):
    """Two paths disjoint at internal taxa iff both sides have >=2 participating taxa."""
    rights = np.flatnonzero(old[a] & (sp[cols]!=sp[cols[b]]))
    lefts = np.flatnonzero(old[:,b] & (sp[rows]!=sp[rows[a]]))
    if min(len(lefts),len(rights))<2:
        return False
    i,j = np.nonzero(old[np.ix_(lefts,rights)])
    if len(i)<2:
        return False
    return (np.unique(sp[rows[lefts[i]]]).size>=2 and
            np.unique(sp[cols[rights[j]]]).size>=2)


def features(node,x,y,seeds,sp):
    rows,a = np.unique(x,return_inverse=True)
    cols,b = np.unique(y,return_inverse=True)
    present = np.zeros((len(rows),len(cols)),bool)
    present[a,b] = True
    old = present.copy()
    old[a[seeds],b[seeds]] = False
    total,clean,possible = paths(present,old)
    i,j = np.nonzero(~old&((total>0)|present))
    result = np.empty(len(i),FEATURES)
    result["key"] = pack(rows[i],cols[j],len(sp))
    result["lca"] = node
    result["seed"] = present[i,j]
    result["paths"] = total[i,j]
    result["clean_paths"] = clean[i,j]
    result["possible"] = possible[i,j]
    result["separate"] = False
    for pos in np.flatnonzero(result["clean_paths"]>=2):
        result["separate"][pos] = separate(old,rows,cols,i[pos],j[pos],sp)
    # Do not count a proposed seed edge as evidence of density for itself.
    result["density"] = (len(x)-result["seed"])/max(present.size-1,1)
    result["rows"],result["columns"] = len(rows),len(cols)
    result["old"],result["size"] = int(old.sum()),present.size
    return result


def blocks(x,y):
    left,u = np.unique(x,return_inverse=True)
    right,v = np.unique(y,return_inverse=True)
    v += len(left)
    n = len(left)+len(right)
    m,labels = connected_components(csr_matrix((np.ones(len(x),np.int8),(u,v)),shape=(n,n)),
                                    directed=False)
    ids = labels[u]
    if not np.array_equal(ids,labels[v]):
        raise ValueError("Split edge")
    a = np.bincount(labels[:len(left)],minlength=m)
    b = np.bincount(labels[len(left):],minlength=m)
    count = np.bincount(ids,minlength=m)
    if np.any(a*b<count) or np.any(count==0):
        raise ValueError("Repeated edge or isolated vertex")
    return ids,a,b,count


def propose(sp,lca,native,seeds,cap=CAP):
    """One independent cross-graph per resolved species split, not family closure."""
    if (np.any(native[:-1]>=native[1:]) or np.any(seeds[:-1]>=seeds[1:]) or
            len(np.intersect1d(native,seeds,assume_unique=True))):
        raise ValueError("Need two disjoint sorted pair sets")
    cuts = binary_cuts(lca,int(sp.max())+1)
    keys = np.r_[native,seeds].astype(np.int64,copy=False)
    x,y = np.divmod(keys,len(sp))
    if np.any(x>=y) or np.any(sp[x]==sp[y]):
        raise ValueError("Unoriented input or within-species call")
    node = lca[sp[x],sp[y]]
    order = np.argsort(node,kind="stable")
    tops,at = np.unique(node[order],return_index=True)
    counts = dict(native=len(native),seeds=len(seeds),unresolved=0,blocks=0,incomplete=0,
                  over_cap=0,opportunities=0,skipped=0)
    output = []
    for tree,start,stop in zip(tops,at,np.r_[at[1:],len(keys)]):
        idx = order[start:stop]
        if not cuts[tree].any():
            counts["unresolved"] += len(idx)
            continue
        swap = cuts[tree,sp[x[idx]]]>0
        if not np.all(cuts[tree,sp[x[idx]]]*cuts[tree,sp[y[idx]]]==-1):
            raise ValueError("Species split mismatch")
        left = np.where(swap,y[idx],x[idx])
        right = np.where(swap,x[idx],y[idx])
        added = idx>=len(native)
        ids,a,b,num = blocks(left,right)
        has_seed = np.bincount(ids[added],minlength=len(num))>0
        incomplete = num!=a*b
        large = a+b>cap
        counts["blocks"] += len(num)
        counts["incomplete"] += int(incomplete.sum())
        counts["over_cap"] += int(large.sum())
        counts["skipped"] += int((a*b-num)[large].sum())
        counts["opportunities"] += int((a*b-num)[~large].sum())
        use = (incomplete|has_seed)&~large
        take = np.flatnonzero(use[ids])
        take = take[np.argsort(ids[take],kind="stable")]
        for loc in np.split(take,1+np.flatnonzero(np.diff(ids[take]))):
            if len(loc):
                output.append(features(tree,left[loc],right[loc],added[loc],sp))
    values = np.concatenate(output) if output else np.empty(0,FEATURES)
    values = values[np.argsort(values["key"])]
    if np.any(np.diff(values["key"])<=0) or np.any(np.isin(values["key"],native)):
        raise ValueError("Duplicate proposal")
    counts.update(proposals=len(values),corners=int((values["paths"]>0).sum()),
                  multi_taxon=int(values["separate"].sum()))
    return values,counts
