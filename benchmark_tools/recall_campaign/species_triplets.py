"""R550. Decompose the full frozen native relation and tabulate induced species triples."""
import os
import sys

import numpy as np
from numba import njit

from teacher_data import Input, validate
from common import HERE, PHY, REC, digest, read, write, timed
from panel import rows
from report import table
from screen_combine import cache
from screen_graft import mapping
import relation_paths as paths


@njit(cache=True)
def partition(adj, vs, complement):
    n = len(adj)
    child = np.full(n,-1,np.int32)
    queue = np.empty(n,np.int32)
    count = 0
    for root in vs:
        if child[root] >= 0:
            continue
        child[root] = count
        tail = 1
        queue[0] = root
        i = 0
        while i < tail:
            v = queue[i]
            i += 1
            for w in vs:
                if child[w] < 0 and (adj[v,w] >= 0) != complement:
                    child[w] = count
                    queue[tail] = w
                    tail += 1
        count += 1
    return child, count


@njit(cache=True)
def decomposition(adj, sp, nsp):
    """Each nonedge belongs to a unique disjoint-union node, not to every ancestor."""
    n = len(sp)
    modules = np.full((n,n), -1, np.int32)
    clear = np.zeros((n,n), np.bool_)
    safe = np.zeros((n,n), np.bool_)
    stack = [np.arange(n,dtype=np.int64)]
    uid = 0
    while stack:
        vs = stack.pop()
        child, count = partition(adj,vs,False)
        union = count > 1
        if not union:
            child, count = partition(adj,vs,True)
            if count == 1:
                raise ValueError("Nontrivial subgraph connected in graph and complement")
        species = np.zeros((count,nsp),np.bool_)
        sizes = np.zeros(count,np.int32)
        for x in vs:
            i = child[x]
            species[i,sp[x]] = True
            sizes[i] += 1
        for k in range(count):
            if sizes[k] > 1:
                stack.append(vs[child[vs] == k])
        if not union:
            continue
        clash = np.zeros((count,count),np.bool_)
        for i in range(count):
            for j in range(i):
                for t in range(nsp):
                    if species[i,t] and species[j,t]:
                        clash[i,j] = clash[j,i] = True
                        break
        degree = np.zeros(n,np.int32)
        for x in vs:
            for y in vs:
                if adj[x,y] >= 0:
                    degree[x] += 1
        for x in vs:
            for y in vs:
                i, j = child[x], child[y]
                if i != j:
                    modules[x,y] = uid+i
                    clear[x,y] = not clash[i,j]
                    # Adding one edge is P4-free iff one child is trivial and
                    # the other endpoint is universal in its own connected child.
                    safe[x,y] = ((sizes[i] == 1 and degree[y] == sizes[j]-1)
                                 or (sizes[j] == 1 and degree[x] == sizes[i]-1))
        uid += count
    if uid >= 2*n:
        raise ValueError("Unexpected number of modules")
    return modules, clear, safe


@njit(cache=True)
def scan_root(genes,sp,lca,adj,edge_counts,n,base):
    m = len(genes)
    modules, clear, safe = decomposition(adj,sp,len(lca))
    out = np.zeros((m*(m-1)//2,13),np.int64)
    seen = np.zeros(len(lca),np.int64)
    count = 0
    witness_id = 0
    for x in range(m):
        for y in range(x+1,m):
            if adj[x,y] >= 0 or sp[x] == sp[y]:
                continue
            if modules[x,y] < 0 or modules[y,x] < 0:
                raise ValueError("Missing union in decomposition")
            witness_id += 1
            ab = lca[sp[x],sp[y]]
            for z in range(m):
                xz, yz = adj[x,z], adj[y,z]
                if xz < 0 or yz < 0:
                    continue
                ac, bc = lca[sp[x],sp[z]], lca[sp[y],sp[z]]
                if ac == bc:
                    k = 0 if ab != ac else 3   # xy|z agrees, or unresolved
                    edge_counts[xz,k] += 1
                    edge_counts[yz,k] += 1
                else:
                    if ab != ac and ab != bc:
                        raise ValueError("Inconsistent species tree")
                    k = 1 if ab == bc else 2  # xz|y, or yz|x
                    edge_counts[xz,k] += 1
                    edge_counts[yz,3-k] += 1
                out[count,5+k] += 1
                if seen[sp[z]] != witness_id:
                    out[count,9+k] += 1
                    seen[sp[z]] = witness_id
            if out[count,5:9].sum() > 0:
                out[count,0] = genes[x]*n+genes[y]
                out[count,1] = base+modules[x,y]
                out[count,2] = base+modules[y,x]
                out[count,3] = clear[x,y]
                out[count,4] = safe[x,y]
                count += 1
    return out[:count].copy()

def scan(g,keys,sp,lca):
    n = len(g)
    a,b = np.divmod(keys,n)
    if (np.any(np.diff(keys) <= 0) or np.any(a >= b) or np.any(a < 0)
            or np.any(g[a]!=g[b]) or np.any(sp[a]==sp[b])):
        raise ValueError("Bad native relation")
    size = np.bincount(g)
    order = np.argsort(g,kind="stable")
    offsets = np.r_[0,size.cumsum()]
    pos = np.empty(n,np.int64)
    pos[order] = np.arange(n) - offsets[g[order]]
    ehome = g[a]
    eorder = np.argsort(ehome,kind="stable")
    start = np.r_[0,np.bincount(ehome,minlength=len(size)).cumsum()]
    records = []
    roles = np.zeros((len(keys),4),np.int32)
    for i in np.flatnonzero((size >= 3) & (np.diff(start) >= 2)):
        members = order[offsets[i]:offsets[i+1]]
        index = eorder[start[i]:start[i+1]]
        adj = np.full((len(members),len(members)),-1,np.int64)
        x, y = pos[a[index]], pos[b[index]]
        adj[x,y] = index
        adj[y,x] = index
        block = scan_root(members, sp[members], lca, adj, roles, n, 2*offsets[i])
        if len(block):
            records.append(block)
    data = np.concatenate(records+[np.empty((0,13),np.int64)])
    data = data[np.argsort(data[:,0])]
    counts = data[:,5:9].sum(axis=0)
    expected = np.array([2*counts[0],counts[1]+counts[2],counts[1]+counts[2],2*counts[3]])
    if (np.any(np.diff(data[:,0])<=0) or not np.array_equal(roles.sum(axis=0), expected)
            or np.any(data[:,9:]>data[:,5:9]) or np.any(roles < 0)
            or np.any(data[:,1] == data[:,2]) or np.isin(data[:,0],keys).any()):
        raise ValueError("Triple count disagreement")
    conflict = data[:,6]+data[:,7] > 0
    summary = dict(triples=int(counts.sum()), agreement=int(counts[0]),
           conflict=int(counts[1]+counts[2]), unresolved=int(counts[3]),
           missing=len(data), missing_conflict=int(conflict.sum()),
           missing_no_support=int((conflict & (data[:,5]==0)).sum()),
           disjoint_conflict=int(data[conflict,3].sum()),
           safe_edge_conflict=int(data[conflict,4].sum()), existing=len(keys),
           existing_conflict=int((roles[:,1:3].sum(axis=1)>0).sum()))
    return summary, data, roles


def run(ds,dest):
    validate()
    dest.mkdir()
    clock = {}
    with timed(clock,"input"):
        d = Input(ds)
        p = REC/f"results/R548-{ds}"
        src = read(p/"verified.json")
        census, = rows(p/"counts.tsv")
        root = d.out/PHY/"species_tree.rooted.nwk"
        previous, = (r for r in rows(HERE/"R222_ledger.tsv") if r["dataset"] == ds and r["mode"] == "phy")
        if (src["code"]!=digest(paths.__file__) or int(census["paths"]) != 0
                or any(digest(p/k) != v for k,v in src["files"].items())
                or src["source"] != digest(REC/f"results/R135-{ds}/phy.npz")
                or digest(root) != previous["tree"]):
            raise ValueError("Different graph or guide")
        old = cache(d,"R135","phy")
        lca = mapping(d)
    with timed(clock,"triples"):
        summary,data,roles = scan(old["groups"],old["keys"],d.sp,lca)
        print(summary,flush=True)
        table(dest/"counts.tsv",[summary])
        np.savez_compressed(dest/"roles.npz",missing=data,existing=roles)
    write(dest/"verified.json",dict(dataset=ds, job=os.environ["SLURM_JOB_ID"], clock=clock,
          code=digest(__file__), tree=digest(root), source=digest(p/"verified.json"),
          files={f.name:digest(f) for f in dest.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
