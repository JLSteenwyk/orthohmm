"""R603. Genome-scale reciprocal clade assignments via sparse species-split buckets."""
import numpy as np
from numba import njit

FIELDS = ("a","b","size_a","size_b","node","edges","affinity","gap","floor")


@njit(cache=True)
def _bucket(sp,lca,off,col,w):
    # Every interspecific undirected contact competes at exactly one split.
    count = np.zeros(len(lca),np.int64)
    for i in range(len(sp)):
        for j in range(off[i],off[i+1]):
            y = col[j]
            if i<y and sp[i]!=sp[y]:
                count[lca[sp[i],sp[y]]]+=1
    end = np.cumsum(count)
    loc = end-count
    x = np.empty(end[-1],np.int32)
    y = np.empty(end[-1],np.int32)
    val = np.empty(end[-1])
    for i in range(len(sp)):
        for j in range(off[i],off[i+1]):
            t = col[j]
            if i<t and sp[i]!=sp[t]:
                node = lca[sp[i],sp[t]]
                k = loc[node]
                x[k],y[k],val[k] = i,t,w[j]
                loc[node]+=1
    return x,y,val,end


def buckets(sp,lca,sym):
    import hierarchy
    nt = int(sp.max())+1
    if (sym.shape!=(len(sp),len(sp)) or np.any(sp<0) or len(lca)<nt or
        lca.shape!=(len(lca),len(lca)) or lca.min()<0 or lca.max()>=len(lca) or
        not sym.has_canonical_format or not np.isfinite(sym.data).all() or
        np.any(sym.data<=0) or len(sp)>=2**31):
        raise ValueError("Invalid split matrix")
    guide = hierarchy.postorder(lca,nt)
    binary = np.zeros(len(lca),bool)
    for node,children in guide:
        binary[node] = len(children)==2
    x,y,w,end = _bucket(sp,lca,sym.indptr,sym.indices,sym.data)
    if np.any(end[:nt]!=0):
        raise ValueError("Invalid taxon LCA")
    return x,y,w,end,binary


@njit(cache=True)
def _head(parent,g):
    while g!=parent[g]:
        parent[g] = parent[parent[g]]
        g = parent[g]
    return g


@njit(cache=True)
def _merge(n,x,y,w,end,binary,balanced):
    parent = np.arange(n,dtype=np.int32)
    size = np.ones(n,np.int32)
    floor = np.ones(n)
    winner = np.empty(n,np.int32)
    degree = np.empty(n,np.int32)
    best = np.zeros(n)
    second = np.zeros(n)
    hit = np.zeros(n)
    rows = np.empty((6,n),np.int32)
    data = np.empty((3,n))
    events = 0
    for node in range(1,len(end)):
        start,stop = end[node-1],end[node]
        if start==stop or not binary[node]:
            continue
        keys = np.empty(stop-start,np.int64)
        for k in range(start,stop):
            a,b = _head(parent,x[k]),_head(parent,y[k])
            if a==b:
                raise ValueError("Invalid split")
            keys[k-start] = min(a,b)*n+max(a,b)
        order = np.argsort(keys,kind="mergesort")
        i = 0
        active = np.empty(min(2*len(order),n),np.int32)
        used = 0
        while i<len(order):
            key = keys[order[i]]
            a,b = key//n,key%n
            j = i
            peak = 0.
            # Sum each gene's best score against this opposite clade;
            # uncovered members count in the denominator.
            va,vb = 0.,0.
            while j<len(order) and keys[order[j]]==key:
                k = start+order[j]
                z = w[k]
                peak = max(peak,z)
                if balanced:
                    u,v = x[k],y[k]
                    if _head(parent,u)!=a:
                        u,v = v,u
                    if z>hit[u]:
                        va+=z-hit[u]
                        hit[u] = z
                    if z>hit[v]:
                        vb+=z-hit[v]
                        hit[v] = z
                j+=1
            val = peak
            if balanced:
                val = min(va/size[a],vb/size[b])
                for loc in range(i,j):
                    k = start+order[loc]
                    hit[x[k]],hit[y[k]] = 0.,0.
            for u,v in ((a,b),(b,a)):
                if best[u]==0.:
                    active[used] = u
                    used+=1
                if val>best[u]:
                    winner[u] = v
                    degree[u] = j-i
                    second[u] = best[u]
                    best[u] = val
                elif val>second[u]:
                    second[u] = val
            i = j
        # Merge simultaneously, not greedily; tied winners are ambiguous.
        for loc in range(used):
            a = active[loc]
            b = winner[a]
            if a>=b or winner[b]!=a:
                continue
            gap = min((best[a]-second[a])/best[a],(best[b]-second[b])/best[b])
            if gap<=1.e-12:
                continue
            floor[a] = min(gap,floor[a],floor[b])
            rows[0,events],rows[1,events] = a,b
            rows[2,events],rows[3,events] = size[a],size[b]
            rows[4,events],rows[5,events] = node,degree[a]
            data[0,events],data[1,events],data[2,events] = best[a],gap,floor[a]
            parent[b] = a
            size[a]+=size[b]
            events+=1
        for loc in range(used):
            a = active[loc]
            best[a],second[a] = 0.,0.
    for i in range(n):
        parent[i] = _head(parent,i)
    return parent,rows[:,:events],data[:,:events]


def infer(sp,ordered,method):
    if method not in ("peak","balanced"):
        raise ValueError(method)
    parent,edges,w = _merge(len(sp),*ordered,method=="balanced")
    size = np.bincount(parent)
    distinct = parent.astype(np.int64)*(int(sp.max())+1)+sp
    if (np.count_nonzero(size)+edges.shape[1]!=len(sp) or
        len(np.unique(distinct))!=len(sp) or np.any(parent[parent]!=parent) or
        np.any(w<=0) or not np.isfinite(w).all() or np.any(edges[5]>edges[2]*edges[3])):
        raise ValueError("Invalid lineage")
    return dict(lineage=parent,**dict(zip(FIELDS,(*edges,*w),strict=True)))


@njit(cache=True)
def _pairs(n,a,b,sa,sb):
    # Emit each induced ortholog pair at its first and only meeting.
    nxt = np.full(n,-1,np.int32)
    tail = np.arange(n,dtype=np.int32)
    total = np.sum(sa.astype(np.int64)*sb)
    keys = np.empty(total,np.int64)
    pos = 0
    for k in range(len(a)):
        x = a[k]
        for i in range(sa[k]):
            y = b[k]
            if x<0:
                raise ValueError("Missing first side")
            for j in range(sb[k]):
                if y<0 or y==x:
                    raise ValueError("Missing second side")
                keys[pos] = min(x,y)*n+max(x,y)
                pos+=1
                y = nxt[y]
            if y!=-1:
                raise ValueError("Second side too large")
            x = nxt[x]
        if x!=-1:
            raise ValueError("First side too large")
        nxt[tail[a[k]]] = b[k]
        tail[a[k]] = tail[b[k]]
    return keys


def pairs(model):
    keys = _pairs(len(model["lineage"]),model["a"],model["b"],model["size_a"],model["size_b"])
    event = np.repeat(np.arange(len(model["a"]),dtype=np.int32),model["size_a"]*model["size_b"])
    order = np.argsort(keys)
    keys = keys[order]
    if (np.diff(keys)<=0).any():
        raise ValueError("Overlapping lineages")
    return keys,event[order]
