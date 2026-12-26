"""Per-taxon-pair matching relaxation for intact, taxon-disjoint family recovery."""
import argparse
import os
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import min_weight_full_bipartite_matching

from ceiling import admissible, connectivity, rec, root
from common import REC, HERE, digest, timed, write
from panel import rows
from reference import Dataset
from report import table
from scores import Outcome, flatten
from screen_bridge import get_hits
from screen_combine import cache
from screen_islands import controls
from screen_sparse import read_extra
from stages import checked


def maximum(u, v):
    """Parallel credits between two source families are a single weighted choice."""
    lhs, a = np.unique(u, return_inverse=True)
    rhs, b = np.unique(v, return_inverse=True)
    if len(lhs) == len(rhs) == len(u):
        return len(u)
    if len(lhs) > len(rhs):
        a, b, lhs, rhs = b, a, rhs, lhs
    n, m = len(lhs), len(rhs)
    if not n:
        return 0
    # One private dummy per row, so using a real edge is optional. A real
    # choice gets 1 + number of affected scoring rows, a dummy gets 1.
    graph = coo_matrix((np.ones(len(a), np.int64), (a,b)), shape=(n, m+n)).tocsr()
    graph.data += 1
    graph += coo_matrix((np.ones(n,np.int64),(np.arange(n),m+np.arange(n))),shape=graph.shape)
    x, y = min_weight_full_bipartite_matching(graph, maximize=True)
    return int(graph[x,y].sum())-n


def capacity(family, a, b, u, v, n):
    # Each intact source can join at most one other source containing a
    # given taxon. Ignore compatibility between different species pairs.
    same = a == b
    if np.any(same):
        raise ValueError("Same-species bridges are not allowed")
    result = np.zeros(n, np.int64)
    if not len(a):
        return result
    low = a < b
    left, right = np.where(low,u,v), np.where(low,v,u)
    lo, hi = np.minimum(a,b), np.maximum(a,b)
    index = np.lexsort((hi,lo,family))
    cuts = (np.diff(lo[index])!=0) | (np.diff(hi[index])!=0) | (np.diff(family[index])!=0)
    for chunk in np.split(index,np.flatnonzero(cuts)+1):
        result[family[chunk[0]]] += maximum(left[chunk],right[chunk])
    return result


def evaluate(r, old, actual, second, g, pre, info, limits):
    sizes, masks, intact, isolated = info
    within = old.tp | second.tp
    base = Outcome(r,pred=within,fp=old.fp & second.fp)
    real_bridge = actual.tp & ~within
    indices = np.flatnonzero(r.positive & r.eligible & ~within)
    x, y = r.x[indices],r.y[indices]
    ok = admissible(x,y,g,intact,sizes,masks,isolated,pre)
    a, b = r.sp[x], r.sp[y]
    u, v = g[x], g[y]
    if r.name == "VGNC":
        family, n = np.zeros(len(indices),int), 1
    else:
        family, n = r.fi[indices], len(r.families)
    previous = actual.score[2]
    for scope, labels in limits.items():
        use = ok if labels is None else ok & (labels[u]==labels[v])
        if np.any(real_bridge[indices] & ~use):
            raise ValueError("Missed actual TP")
        higher = capacity(family[use],a[use],b[use],u[use],v[use],n)
        real = real_bridge[indices]
        if capacity(family[real],a[real],b[real],u[real],v[real],n).sum() != real.sum():
            raise ValueError("Actual predictions violate bound")
        counts = base.counts.copy()
        counts[:,0] += higher
        counts[:,2] -= higher
        upper = flatten(r,counts)
        original, = (z for z in rows(HERE/"R161_bounds.tsv") if z["endpoint"]==r.name and
                      z["mode"]=="phy" and z["scope"]==scope)
        if (np.any(counts < 0) or np.any(actual.counts[:,0] > counts[:,0])
                or upper[2] > float(original["upper_f1"])+1e-13 or previous > upper[2]+1e-13):
            raise ValueError("Failed to enclose observed or nested bounds")
        previous = upper[2]
        yield dict(endpoint=r.name, mode="phy", scope=scope,
                   observed_f1=actual.score[2], unconstrained=use.sum(), capacity=higher.sum(),
                   incompatible=use.sum()-higher.sum(), observed_added=real.sum(),
                   room_count=int(higher.sum()-real.sum()), unreachable=counts[:,2].sum(),
                   upper_precision=upper[0], upper_recall=upper[1], upper_f1=upper[2],
                   original_upper_f1=original["upper_f1"])


def run(dataset, dest):
    dest.mkdir(parents=True)
    clock = {}
    with timed(clock,"load"):
        d = Dataset(dataset)
        pre, _, can, g, methods = controls(d)
        alt = root(d,can,g,"equal") if d.name=="qfo" else None
        treatment = cache(d,"R135","phy")
        lengths = checked(REC/f"results/R003-{dataset}","trace.npz","trace")["lengths"]
        extra = read_extra(d,"R053")
        leaders = rec.evidence.leaders(d.sp,get_hits(d),tuple(extra[k] for k in ("x","y","score")))
        plan = rec.RecoveryPlan.prepare(d.sp,pre,can,lengths,leaders,phylogenetic=True)
        sizes, rich, masks = rec.composition(g,d.sp)
        initial = np.bincount(can)[can]
        intact = sizes[g] == initial
        isolated = (initial == 1)&(np.bincount(pre)[pre] > 1)
        limits = {"filtered":connectivity(plan,g,intact,sizes,rich,True),
                  "all_proposals":connectivity(plan,g,intact,sizes,rich,False),"no_link_limit":None}
    output = []
    for r, old in zip(d.refs,methods["phy"]):
        with timed(clock,r.name):
            actual = Outcome(r,pairs=treatment["keys"]) if r.qfo else Outcome(r,groups=treatment["groups"])
            second = Outcome(r,pairs=alt) if r.qfo else old
            info = (sizes,masks,intact,isolated)
            output.extend(evaluate(r,old,actual,second,g,pre,info,limits))
    table(dest/"capacity.tsv",output)
    write(dest/"verified.json",dict(dataset=d.name,job=os.environ["SLURM_JOB_ID"],clock=clock,
          code=digest(__file__),files={"capacity.tsv":digest(dest/"capacity.tsv")}))


if __name__=="__main__":
    p = argparse.ArgumentParser()
    p.add_argument("dataset")
    p.add_argument("run")
    args = p.parse_args()
    run(args.dataset,REC/f"results/{args.run}")
