"""R328. Match slots of copy classes defined by the observed orthology graph."""
from collections import defaultdict
import os
import sys
import numpy as np

import slot_assignment as model
from common import REC, digest, timed, write
from cross_corners import binary_cuts
from reference import contains, packed
from report import table


def classify(sp, tree, group, prior, x, y):
    """Return the representative for each oriented slot and all its copies.

    At a resolved LCA, an exact nonempty match to the opposite daughter
    implies that vacancy in one partner species holds for the entire class.
    Copies without bilateral hits still count in the class denominators.
    """
    ntax, nodes = int(sp.max())+1, len(tree)
    cuts = binary_cuts(tree,ntax)
    def code(a,node):
        return (group[a].astype(np.int64)*ntax+sp[a])*nodes+node
    node = tree[sp[x],sp[y]]
    wanted = np.unique(code(x,node))
    lo,hi = np.divmod(prior,len(sp))
    left,right = [],[]
    for a,b in ((lo,hi),(hi,lo)):
        where = tree[sp[a],sp[b]]
        use = (cuts[where,sp[a]]!=0)&contains(wanted,code(a,where))
        left.append(a[use]*nodes+where[use])
        right.append(b[use])
    keys,targets = np.concatenate(left),np.concatenate(right)
    order = np.lexsort((targets,keys))
    idx,off,count = np.unique(keys[order],return_index=True,return_counts=True)
    partners = targets[order]
    catalog = defaultdict(list)
    for k,p,c in zip(idx,off,count,strict=True):
        g,t = divmod(int(k),nodes)
        catalog[t,sp[g],group[g],partners[p:p+c].tobytes()].append(g)
    copies = {}
    lookup = {}
    for (t,s,_,targets),genes in catalog.items():
        if len(genes)<2:
            continue
        rep = genes[0]
        votes = len(np.unique(sp[np.frombuffer(targets,dtype=partners.dtype)]))
        copies[rep,t] = (genes,votes)
        for gene in genes[1:]:
            lookup[gene*nodes+t] = rep
    slots,order = np.unique(x*nodes+node,return_inverse=True)
    labels = np.array([lookup.get(k,k//nodes) for k in slots],np.int64)
    return labels[order],copies


def balance(ids, genes, values, count):
    # A missing member contributes zero, not the best score of its sister.
    starts = int(genes.max(initial=0))+1
    unique,inv = np.unique(ids*starts+genes,return_inverse=True)
    best = np.zeros(len(unique))
    np.maximum.at(best,inv,values)
    return np.bincount(unique//starts,weights=best,minlength=len(count))/count


def grouping(keys,sp,tree,g,prior,relative,mutual):
    n = len(g)
    lo,hi = np.divmod(keys,n)
    if np.any(g[lo]!=g[hi]) or np.any(sp[lo]==sp[hi]) or not np.all(relative>0):
        raise ValueError("Not a bilateral internal comparison")
    rep,copies = classify(sp,tree,g,prior,np.r_[lo,hi],np.r_[hi,lo])
    a,b = np.split(rep,2)
    grouped,ids = np.unique(packed(a,b,n),return_inverse=True)
    u,v = np.divmod(grouped,n)
    cut = tree[sp[u],sp[v]]
    def members(p):
        return [copies.get((x,t),([x],0)) for x,t in zip(p,cut,strict=True)]
    left,right = members(u),members(v)
    nl,nr = (np.array([len(m[0]) for m in side],int) for side in (left,right))
    support = np.array([min(d[1] for d in pair if len(d[0])>1)
                        if any(len(d[0])>1 for d in pair) else 0
                        for pair in zip(left,right,strict=True)],int)
    maximum,anchor = np.zeros(len(u)),np.zeros(len(u))
    np.maximum.at(maximum,ids,np.sqrt(relative[:,0]*relative[:,1]))
    np.maximum.at(anchor,ids,mutual)
    means = []
    for first,count in ((a<b,nl),(a>b,nr)):
        means.append(balance(ids,np.where(first,lo,hi),
                             np.where(first,relative[:,0],relative[:,1]),count))
    scores = np.column_stack([maximum,np.sqrt(means[0]*means[1])])
    if np.any(scores<=0) or np.any(scores>1+1e-10):
        raise ValueError("Invalid class score")
    return grouped,ids,left,right,nl,nr,support,scores,anchor


def expand(keys,sp,tree,g,prior,rel,mutual):
    z,ids,left,right,nl,nr,support,scores,anchor = grouping(keys,sp,tree,g,prior,rel,mutual)
    margin,large,stats = model.assignments(*model.slots(z,sp),scores)
    # Abstain on blocks larger than the assignment cap on either side.
    active = (margin>model.FLOOR).any(axis=1)&(np.maximum(nl,nr)<=model.CAP)
    loc = np.flatnonzero(active)
    blocks = nl*nr
    indices = np.repeat(loc,blocks[active])
    proposals = np.repeat(z[active],blocks[active])
    start = np.cumsum(blocks[active])-blocks[active]
    for i in np.flatnonzero(blocks[active]>1):
        k = loc[i]
        proposals[start[i]:start[i]+blocks[k]] = packed(
              np.repeat(left[k][0],nr[k]),np.tile(right[k][0],nl[k]),len(sp))
    order = np.argsort(proposals)
    proposals = proposals[order]
    indices = indices[order]
    direct = contains(keys,proposals)
    if not np.array_equal(proposals[direct],keys[active[ids]]) or np.any(np.diff(proposals)<=0):
        raise ValueError("Repeated or missing class member")
    empty = model.graph.vacant(sp,prior)
    a,b = np.divmod(proposals,len(sp))
    if np.any(g[a]!=g[b]) or not np.all(empty[a,sp[b]]&empty[b,sp[a]]):
        raise ValueError("Not a vacant class")
    info = dict(keys=proposals,block=indices,margin=margin[indices],witness=support[indices],
                reciprocal=anchor[indices],size=blocks[indices],direct=direct)
    stats.update(bilateral=len(keys),classes=len(z),bundles=int((blocks>1).sum()),
                 selected=len(loc),selected_bundles=int((blocks[active]>1).sum()),
                 admitted=len(proposals),inherited=int((~direct).sum()))
    return info,stats


def run(name,dest):
    model.graph.validate()
    dest.mkdir()
    clock = {}
    with timed(clock,"input"):
        d = model.graph.Input(name)
        tree = model.evidence.mapping(d)
        c = model.graph.cache(d,"R135","phy")
        g,prior = c["groups"],c["keys"]
        p = model.graph.cache(d,"R201","prior")
        h = model.graph.Leaders(*(p[k] for k in ("offset","target","score","runner")))
        z = model.graph.cache(d,"R320","eligible")
        x,y = np.divmod(z["keys"],len(g))
        selected = np.all(z["weights"]>0,axis=1)&(g[x]==g[y])
        keys,weights = z["keys"][selected],z["weights"][selected]
        rel,mutual = model.normalized(keys,weights,d.sp,h)
    with timed(clock,"assignment"):
        info,stats = expand(keys,d.sp,tree,g,prior,rel,mutual)
    with timed(clock,"tracks"):
        info["tracks"] = model.evidence.observed(info["keys"],d.sp,tree,h,model.evidence.tracks(d.sp,h))
        table(dest/"counts.tsv",[stats])
        np.savez_compressed(dest/"teams.npz",**info)
    write(dest/"verified.json",dict(dataset=name,job=os.environ["SLURM_JOB_ID"],clock=clock,
            script=digest(__file__),model=digest(model.__file__),
            files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
