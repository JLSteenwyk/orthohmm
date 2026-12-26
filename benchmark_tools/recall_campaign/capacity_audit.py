"""Independent matching certificates and single-assumption relaxations, not inference."""
import argparse
import os
import warnings

import numpy as np
from scipy.optimize import linprog, OptimizeWarning
from scipy.sparse import coo_matrix

from ceiling import rec, root, connectivity
from common import HERE, REC, digest, write, timed
from panel import rows
from reference import Dataset
from report import table
from scores import Outcome, flatten
from screen_bridge import get_hits
from screen_combine import cache
from screen_islands import controls
from screen_sparse import read_extra
from stages import checked


def certify(graph, weights, b, match, cover):
    # Feasible matching and feasible covering of equal integer value
    # certify the optimum even if the LP library used floating point.
    if np.any(match < 0) or np.any(graph.T@match > b):
        raise ValueError("Infeasible matching")
    if np.any(cover < 0) or np.any(graph@cover < weights):
        raise ValueError("Infeasible cover")
    if b@cover != weights@match:
        raise ValueError("Nonzero primal-dual gap")


def relaxation(units, first, second, src, dst, copies, n, copy_limit):
    if np.any(first==second):
        raise ValueError("Cross-species endpoints only")
    if len(units)==0:
        return np.zeros(n,int),{}
    # One unit per RefOG/SwissTree. Consolidate all VGNC or BUSCO pairs,
    # as those are micro scores; there is one pooled TreeFam-A reference.
    cross = first < second
    keys = np.column_stack([units, np.minimum(first,second), np.maximum(first,second),
        np.where(cross,src,dst), np.where(cross,dst,src), copies]).astype(np.int64)
    edges, weights = np.unique(keys, return_counts=True, axis=0)
    nodes = np.vstack((edges[:,[0,1,2,3]],edges[:,[0,1,2,4]]))
    labels, lin = np.unique(nodes, return_inverse=True, axis=0)
    count, npairs = len(labels),len(edges)
    links = np.arange(npairs)
    # Also cap each individual choice at one even if both nodes have
    # surplus capacity. Otherwise the same pair could be counted twice.
    data = np.r_[lin,count+links]
    matrix = coo_matrix((np.ones(len(data),np.int64),(np.tile(links,3),data)),
                        shape=(npairs,count+npairs)).tocsr()
    b = np.ones(count+npairs,np.int64)
    if copy_limit != 1:
        b[lin[np.tile(edges[:,5].astype(bool),2)]]=copy_limit
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore",message="Unrecognized options detected.*threads",category=OptimizeWarning)
        result = linprog(b, A_ub=-matrix, b_ub=-weights, bounds=(0,None),
                         method="highs", options={"threads":1})
    if not result.success:
        raise ValueError(result.message)
    x = np.rint(-result.ineqlin.marginals).astype(np.int64)
    y = np.rint(result.x).astype(np.int64)
    certify(matrix,weights,b,x,y)
    counts = np.bincount(edges[:,0],weights=x*weights,minlength=n).astype(int)
    return counts, dict(edges=edges, weights=weights, match=x, cover=y, caps=b, cols=data)


def constraints(sp, groups, bsize, previous, x, y):
    # Direct set implementation independent of the bit-mask occupancy checks.
    needed = np.unique(np.r_[groups[x],groups[y]])
    lineages = {i:set() for i in needed}
    for i in np.flatnonzero(np.isin(groups,needed)):
        lineages[groups[i]].add(sp[i])
    size = np.bincount(groups)[groups]
    free = np.fromiter((not (lineages[groups[a]] & lineages[groups[b]]) for a,b in zip(x,y)),bool,len(x))
    unbroken = (size[x]==bsize[x]) & (size[y]==bsize[y])
    orig = np.bincount(previous)[previous]
    island = (bsize==1) & (orig>1)
    internal = island[x] & island[y] & (previous[x]==previous[y])
    separate = internal | (~island[x] & ~island[y])
    possible = free & (size[x]+size[y] <= 200)
    return possible, unbroken, internal, separate


def audit(r, old, second, current, g, pre, bsize, sets, dest):
    base_tp = old.tp | second.tp
    eligible = np.flatnonzero(r.positive & r.eligible & ~base_tp)
    x, y = r.x[eligible],r.y[eligible]
    u, v = g[x], g[y]
    micro = r.name in ("VGNC","Three Kingdoms")
    units = np.zeros(len(x),int) if micro else r.fi[eligible]
    n = 1 if micro else len(r.families)
    possible, intact, internal, separate = constraints(r.sp,g,bsize,pre,x,y)
    bounds = {row["scope"]:row for row in rows(HERE/"R167_capacity.tsv") if row["endpoint"]==r.name}
    normal = possible & intact & separate
    rules = [(key,normal & (c[u]==c[v]),1) for key,c in sets.items()]
    rules.extend([("no_link_limit",normal,1),("allow_split_sources",possible & separate,1),
                  ("open_copy_sources",possible & intact,1),
                  ("allow_two_copies",normal,2), ("allow_three_copies",normal,3),
                  ("allow_unbounded_copies",normal,len(r.x)),
                  ("allow_within_group_positives",normal,1)])
    for label, mask, limit in rules:
        within = base_tp.copy()
        if label=="allow_within_group_positives":
            within[eligible] |= u==v
        basis = Outcome(r,pred=within,fp=old.fp & second.fp)
        gain, cert = relaxation(units[mask],r.sp[x[mask]],r.sp[y[mask]],u[mask],v[mask],
                                internal[mask],n,limit)
        counts = basis.counts.copy()
        if micro:
            counts = counts.sum(axis=0,keepdims=True)
            if r.name == "Three Kingdoms":
                # BUSCO FP attributions can be fractional across two groups,
                # but the total, including all groups, is a whole number.
                assert counts[0,1] == len(basis.fp)
        counts[:,0] += gain
        counts[:,2] -= gain
        upper = flatten(r,counts)
        if label in bounds:
            prior = bounds[label]
            if int(prior["capacity"])!=gain.sum() or float(prior["upper_f1"])!=upper[2]:
                raise ValueError(("Mismatch with sparse solver",r.name,label,upper,prior))
        if upper[2] < current.score[2]:
            raise ValueError("Actual score exceeds bound")
        file = dest/f"{r.name}_{label}.npz"
        np.savez_compressed(file,**cert)
        yield dict(endpoint=r.name,scope=label,verified_r167=label in bounds,
              allowed=mask.sum(),capacity=gain.sum(),precluded=mask.sum()-gain.sum(),
              unavoidably_lost=int(counts[:,2].sum()),upper_precision=upper[0],upper_recall=upper[1],
              upper_f1=upper[2],gain_over_no_link=upper[2]-float(bounds["no_link_limit"]["upper_f1"]),
              certificate_sha=digest(file))


def run(dataset,dest):
    dest.mkdir(parents=True)
    clock = {}
    with timed(clock,"load"):
        d=Dataset(dataset)
        pre,_,can,g,control=controls(d)
        chosen=cache(d,"R135","phy")
        alt=root(d,can,g,"equal") if d.name=="qfo" else None
        lengths=checked(REC/f"results/R003-{dataset}","trace.npz","trace")["lengths"]
        extra=read_extra(d,"R053")
        leaders=rec.evidence.leaders(d.sp,get_hits(d),tuple(extra[k] for k in ("x","y","score")))
        plan=rec.RecoveryPlan.prepare(d.sp,pre,can,lengths,leaders,phylogenetic=True)
        sizes,rich,_=rec.composition(g,d.sp)
        bsize=np.bincount(can)[can]
        sets={name:connectivity(plan,g,sizes[g]==bsize,sizes,rich,flag)
              for name,flag in (("filtered",True),("all_proposals",False))}
    data=[]
    for r,old in zip(d.refs,control["phy"]):
        with timed(clock,r.name):
            current=Outcome(r,pairs=chosen["keys"]) if r.qfo else Outcome(r,groups=chosen["groups"])
            second=Outcome(r,pairs=alt) if r.qfo else old
            data.extend(audit(r,old,second,current,g,pre,bsize,sets,dest))
    table(dest/"certificates.tsv",data)
    write(dest/"verified.json",dict(dataset=d.name,job=os.environ["SLURM_JOB_ID"],clock=clock,
           code=digest(__file__),files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("dataset")
    p.add_argument("run")
    args=p.parse_args()
    run(args.dataset, REC/f"results/{args.run}")
