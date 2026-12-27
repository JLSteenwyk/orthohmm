"""R938. Withdraw ambiguous donor contacts, never completing or deleting old calls."""
from collections import Counter
from functools import lru_cache

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

from family_exchange import Product, check, conflicts, fracture


LOCK = "6f000d65c9b9700aae19c07b532648580c94e2f70ede52f47a6f07bd410d9d27"
RULES = ("raw","slots","unique","open","path_only","vacant")


def initial(a,b,sp):
    n = len(sp)
    check(a,sp)
    check(b,sp)
    # If neither set extends outside the other, the two candidates are identical.
    changed = fracture(b.candidate,a.candidate) | fracture(a.candidate,b.candidate)
    raw = np.setdiff1d(b.pairs,a.pairs,assume_unique=True)
    i,j = np.divmod(raw,n)
    if np.any(b.candidate[i]!=b.candidate[j]):
        raise ValueError("Donor pairs outside trees")
    raw = raw[changed[i]]
    used,many = conflicts(raw,a.pairs,sp)
    return raw,used,many


def regions(groups,added):
    n = len(groups)
    i,j = np.divmod(added,n)
    g = coo_matrix((np.ones(len(added),np.int64),(groups[i],groups[j])),shape=(n,n))
    _,components = connected_components(g,directed=False)
    return np.unique(components[groups],return_inverse=True)[1].reshape(-1)


def combine(a,added,sp):
    g = regions(a.groups,added)
    result = Product(a.candidate,g,np.sort(np.r_[a.pairs,added]))
    check(result,sp)
    return result


def slices(labels,n):
    order = np.argsort(labels,kind="stable")
    endpoints = np.bincount(labels,minlength=n).cumsum()
    def part(i):
        return order[(endpoints[i-1] if i else 0):endpoints[i]]
    return part


def blocks(a,extra):
    """Component-local indices for every old edge and all of its possible extensions."""
    n = len(a.groups)
    component = regions(a.groups,extra)
    k = int(component.max()+1)
    vertices = slices(component,k)
    before = slices(component[a.pairs//n],k)
    options = component[extra//n]
    after = slices(options,k)
    for block in np.unique(options):
        genes = vertices(block)
        if len(genes)>32768:
            raise ValueError("Block exceeds allocation")
        def coordinates(keys):
            pair = np.divmod(keys,n)
            ij = np.searchsorted(genes,pair)
            if not np.array_equal(genes[ij],pair):
                raise ValueError("Edge outside block")
            return ij.T
        loc = after(block)
        yield genes,coordinates(a.pairs[before(block)]),loc,coordinates(extra[loc])


def masks(sp,lca):
    # For an induced path z-x-y, z must be in the child of LCA(x,y) containing y.
    cells = {}
    for i,t in enumerate(sp):
        cells[t] = cells.get(t,0) | (1<<i)
    def tips(x,y):
        q = lca[x,y]
        return sum(bits for z,bits in cells.items() if lca[x,z]==q and lca[z,y]!=q)
    @lru_cache(maxsize=None)
    def side(x,y):
        return tips(x,y)
    return side


def adjacency(n,edges):
    rows = [0]*n
    for a,b in edges:
        rows[a] |= 1<<b
        rows[b] |= 1<<a
    return rows


def judge(graph,sp,allowed):
    """Test each optional edge in both end positions and the middle of an induced P4."""
    @lru_cache(maxsize=8192)
    def neighborhoods(mask):
        union,intersection = 0,-1
        while mask:
            bit = mask & -mask
            mask ^= bit
            neighbors = graph[bit.bit_length()-1]
            union |= neighbors
            intersection &= neighbors
        return union,intersection

    def detect(x,y):
        left = graph[x] & ~(graph[y] | 1<<y)
        right = graph[y] & ~(graph[x] | 1<<x)
        if not (left or right):
            return 0
        outside = ~(graph[x] | graph[y])
        # Outer role: an exclusive neighbor continues to a vertex adjacent to
        # neither endpoint. Middle role: two exclusive neighbors lack an edge.
        a,shared = neighborhoods(left)
        b,_ = neighborhoods(right)
        path = bool((a|b)&outside or right & ~shared)
        triplet = allowed is not None and bool(
            left & ~allowed(sp[x],sp[y]) or right & ~allowed(sp[y],sp[x]))
        return int(path) + 2*int(triplet)
    return detect


def prune(graph,sp,pairs,chosen,allowed):
    """Return final local indices and loss counts by rejection round."""
    current = [(int(i),*pairs[i]) for i in chosen]
    rows = graph.copy()
    for _,a,b in current:
        rows[a] |= 1<<b
        rows[b] |= 1<<a
    history = []
    while current:
        test = judge(rows,sp,allowed)
        drop = [(i,a,b,k) for i,a,b in current if (k:=test(a,b))]
        if not drop:
            break
        # Deletions can uncover new paths. Update only after all edges were scored.
        gone = set()
        for i,a,b,k in drop:
            gone.add(i)
            rows[a] ^= 1<<b
            rows[b] ^= 1<<a
        history.append(Counter(k for _,_,_,k in drop))
        current = [row for row in current if row[0] not in gone]
    return [i for i,_,_ in current],history


def fixed(a,b,sp,lca):
    raw,used,many = initial(a,b,sp)
    saved = dict(raw=raw,slots=raw[~used])
    initial_masks = dict(unique=~(used|many),open=np.ones(len(raw),bool),path_only=~used,vacant=~used)
    retain = {r:np.zeros(len(raw),bool) for r in initial_masks}
    rounds = {r:Counter() for r in initial_masks}
    big = count = 0
    for genes,old,index,new in blocks(a,raw):
        count += 1
        big = max(len(genes),big)
        graph = adjacency(len(genes),old.tolist())
        local = sp[genes].tolist()
        allowed = masks(local,lca)
        pairs = new.tolist()
        for label,use in initial_masks.items():
            take = np.flatnonzero(use[index])
            active,removed = prune(graph,local,pairs,take,None if label=="path_only" else allowed)
            retain[label][index[active]] = True
            for step,row in enumerate(removed,1):
                for cause,num in row.items():
                    rounds[label][step,cause] += num
    log = []
    for key,trace in rounds.items():
        saved[key] = raw[retain[key]]
        n = int(initial_masks[key].sum())
        for step in range(1,2+max((s for s,_ in trace),default=0)):
            path,triplet,both = (trace[step,j] for j in (1,2,3))
            n -= path + triplet + both
            log.append(dict(rule=key,step=step,path=path,triple=triplet,both=both,remaining=n))
        if n!=len(saved[key]):
            raise ValueError("Inconsistent history")
    if tuple(saved)!=RULES:
        raise ValueError("Missing comparison")
    return saved,log,dict(proposals=len(raw),occupied=int(used.sum()),multi=int((~used&many).sum()),
                          components=count,largest_block=big)
