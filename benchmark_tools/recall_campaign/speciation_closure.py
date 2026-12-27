"""R625: least positive completion on a fixed binary speciation guide.

For each split join the opposite sides within each connected component of
the positive graph restricted to the clade. Only asserted positive links
are input. This is a conditional model check, not a claim about true labels.
"""
import os
import sys

import numpy as np
from numba import njit

from common import PHY, REC, digest, timed, write
from teacher_data import Input, validate, cache, mapping
from reference import contains
from report import table
from hierarchy import postorder


def check_guide(lca, nt):
    if (lca.dtype.kind not in "iu" or lca.shape != (2*nt-1,2*nt-1) or nt<1 or
            np.min(lca)<0 or np.max(lca)>=len(lca)):
        raise ValueError("Expected rooted binary guide")
    guide = postorder(lca,nt)
    for node,kids in guide:
        if len(kids)!=2:
            raise ValueError("Not a binary guide")
        a,b = kids
        for child in kids:
            descendants = np.flatnonzero(lca[child]==child)
            if np.any(lca[node,descendants]!=node):
                raise ValueError("Invalid ancestor")
        if not np.all(lca[np.ix_(lca[a]==a,lca[b]==b)]==node):
            raise ValueError("Incorrect split")
    return guide


@njit(cache=True)
def _complete(sp,lca,keys,order,maximum):
    """Each pair is seen once at its first connecting split."""
    n = len(sp)
    owner = np.arange(n,dtype=np.int32)
    size = np.ones(n,np.int32)
    least = owner.copy()
    tail = owner.copy()
    nxt = np.full(n,-1,np.int32)
    spanning = np.empty(n,np.int64)
    split = np.empty(n,np.int32)
    out = np.empty(maximum,np.int64)
    count = used = 0
    for pos in order:
        x,y = divmod(keys[pos],n)
        a,b = owner[x],owner[y]
        if a == b:
            continue
        node = lca[sp[x],sp[y]]
        if size[a] < size[b]:
            a,b = b,a
        spanning[used] = keys[pos]
        split[used] = node
        used += 1
        # Lower clades are already complete. Never join opposite sides
        # of an earlier split just because of a link to its outgroup.
        i = a
        while i >= 0:
            j = b
            while j >= 0:
                if lca[sp[i],sp[j]] == node:
                    if count>=maximum:
                        raise ValueError("Completion exceeds capacity")
                    out[count] = np.int64(min(i,j))*n+max(i,j)
                    count += 1
                j = nxt[j]
            i = nxt[i]
        j = b
        while j>=0:
            owner[j] = a
            j = nxt[j]
        least[a] = min(least[a],least[b])
        nxt[tail[a]] = b
        tail[a] = tail[b]
        size[a] += size[b]
    return out[:count],least[owner],spanning[:used],split[:used]


def complete(sp, lca, keys, limit):
    if (not len(sp) or sp.dtype.kind not in "iu" or sp.ndim!=1 or sp.min()<0 or
          keys.dtype.kind!="i" or keys.ndim!=1 or limit<0):
        raise ValueError("Invalid roster")
    n = len(sp)
    check_guide(lca,int(sp.max())+1)
    a,b = np.divmod(keys,n)
    if (np.any(keys<0) or np.any(a>=b) or np.any(np.diff(keys)<=0) or
            np.any(sp[a]==sp[b])):
        raise ValueError("Expected a sorted set of cross-species pairs")
    split = lca[sp[a],sp[b]]
    order = np.argsort(split,kind="stable")
    full,unit,tree,branch = _complete(sp,lca,keys,order,limit)
    full.sort()
    if (np.any(np.diff(full)<=0) or not contains(full,keys).all() or
            np.any(unit[a]!=unit[b]) or np.any(np.diff(branch)<0)):
        raise ValueError("Not an extension")
    return full,unit,tree,branch


def products(block):
    sizes = np.bincount(block)
    return int(sizes @ (sizes-1))//2


def measure(sp, lca, old, act):
    g, required = old["groups"], old["keys"]
    u,v = np.divmod(required,len(sp))
    if len(g)!=len(sp) or not np.array_equal(g[u],g[v]):
        raise ValueError("Unassigned contact")
    limit = products(g)
    if limit>100_000_000:
        raise ValueError("Estimate resources before running a larger panel")
    extended,unit,tree,branch = complete(sp,lca,required,limit)
    extra = extended[~contains(required,extended)]
    a,b = np.divmod(extra,len(g))
    if (not np.array_equal(g[unit],g) or not np.array_equal(unit[a],unit[b]) or
           np.any(sp[a]==sp[b])):
        raise ValueError("Not within prior components")
    changed = np.unique(unit[a])
    by = np.isin(unit,changed)
    raw_split = lca[sp[u],sp[v]]
    new_split = lca[sp[a],sp[b]]
    atoms = (unit==np.arange(len(unit))).sum()
    if atoms+len(tree)!=len(unit):
        raise ValueError("Invalid witness count")
    for node,kids in check_guide(lca,int(sp.max())+1):
        act.append(dict(node=node,child_a=kids[0],child_b=kids[1],
            raw=int((raw_split==node).sum()),tree=int((branch==node).sum()),
            added=int((new_split==node).sum())))
    stats = dict(calls=len(required),units=int(atoms),changed=len(changed),
                 genes_touched=int(by.sum()),families_touched=len(np.unique(g[by])),
                 internal_pairs=products(unit),additional=len(extra),
                 existing_in_changed_units=int(by[u].sum()),across_groups=0)
    return dict(extra=extra,atoms=unit,tree=tree,node=branch,affected=by),stats


def run(ds,dest):
    validate()
    dest.mkdir()
    clock,act = {},[]
    with timed(clock,"inputs"):
        d = Input(ds)
        lca = mapping(d)
        old = cache(d,"R135","phy")
        inputs = dict(guide=digest(d.out/PHY/"species_tree.rooted.nwk"),
                      native=digest(REC/f"results/R135-{ds}/phy.npz"))
    with timed(clock,"completion"):
        data,summary = measure(d.sp,lca,old,act)
        print(summary,flush=True)
    with timed(clock,"export"):
        np.savez(dest/"relation.npz",**data)
        table(dest/"splits.tsv",act)
        table(dest/"counts.tsv",[summary])
    validate()
    write(dest/"verified.json",dict(dataset=ds,job=os.environ["SLURM_JOB_ID"],clock=clock,
        inputs=inputs,code=digest(__file__),files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1], REC/"results"/sys.argv[2])
