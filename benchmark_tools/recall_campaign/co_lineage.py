"""R404. Jointly infer recent duplicates and cross-split orthology on a species guide."""
from collections import defaultdict
import os
import sys

import numpy as np

import hierarchy as model
from common import HERE,REC,digest,timed,write
from panel import rows
from reference import contains,packed
from report import table

METHODS = {m+"_"+("shared" if shared else "open"):(m,shared)
           for m in model.MODES for shared in (False,True)}


def recruits(a,sp,current,matched,matrix,mode,shared):
    """Unmatched C -> B with anchor A <-> B and Within(C,A) >= Across(A,B).

    Evaluate against the original winners only. A copy cannot recruit
    another copy, nor can an ambiguous best outgroup act as a bridge.
    """
    if not matched or len(matched)==len(current):
        return {}
    anchors = {j:i for i,j in matched}
    used = set(anchors.values())
    across,gaps = model.top(a)
    orphan = [int(i) for i in np.flatnonzero(gaps>1e-12)
              if i not in used and across[i] in anchors]
    if not orphan:
        return {}
    g,offset = model.order(current)
    within = model.affinity(matrix[np.ix_(g,g)],offset,offset,mode)
    copied = defaultdict(list)
    for c in orphan:
        j = int(across[c])
        i = anchors[j]
        if within[c,i]<max(a[c,j],a[i,j]):
            continue
        if shared and not np.intersect1d(sp[current[c][0]],sp[current[i][0]]).size:
            continue
        copied[i].append(c)
    return copied


def exclusivity(row,winners):
    """Worst fractional runner-up margin once the assigned side is excluded."""
    remaining = row.copy()
    remaining[winners] = 0
    return 1-remaining.max()/row[winners[0]]


def infer(guide,sp,matrix,mode,shared):
    live = defaultdict(list)
    for i,species in enumerate(sp):
        live[int(species)].append((np.array([i],np.int32),1.))
    calls = []
    for node, children in guide:
        blocks = [live.pop(c) for c in children if c in live]
        if not blocks:
            continue
        if len(blocks)!=2:
            live[node] = [g for block in blocks for g in block]
            continue
        left,right = blocks
        x,ix = model.order(left)
        y,iy = model.order(right)
        score = model.affinity(matrix[np.ix_(x,y)],ix,iy,mode)
        anchors = [(i,j) for i,j,gap,p in model.matches(score)]
        copies = recruits(score,sp,left,anchors,matrix,mode,shared)
        others = recruits(score.T,sp,right,[(j,i) for i,j in anchors],matrix,mode,shared)
        a_top,a_gap = model.top(score)
        b_top,b_gap = model.top(score.T)
        seen_a,seen_b = set(),set()
        for i,j in anchors:
            a = [i]+copies.get(i,[])
            b = [j]+others.get(j,[])
            if seen_a.intersection(a) or seen_b.intersection(b) or a_top[i]!=j or b_top[j]!=i:
                raise ValueError("Duplicated claim")
            seen_a.update(a)
            seen_b.update(b)
            u = np.concatenate([left[k][0] for k in a])
            v = np.concatenate([right[k][0] for k in b])
            gap = min(exclusivity(score[:,j],a),exclusivity(score[i],b),
                      *a_gap[a[1:]],*b_gap[b[1:]])
            floor = min(gap,*(left[k][1] for k in a),*(right[k][1] for k in b))
            if not 0<floor<=gap<=1.:
                raise ValueError("Ambiguous claim")
            live[node].append((np.sort(np.r_[u,v]),floor))
            # Never add pairs within one side, even between newly joined families.
            calls.append((u,v,gap,floor,score[i,j],len(a)+len(b)-2))
        live[node].extend(g for i,g in enumerate(left) if i not in seen_a)
        live[node].extend(g for i,g in enumerate(right) if i not in seen_b)
    roots, = live.values()
    cluster = np.full(len(sp),-1,np.int32)
    for indices,v in roots:
        if np.any(cluster[indices]>=0) or len(indices)!=len(np.unique(indices)):
            raise ValueError("Duplicated copy")
        cluster[indices] = indices.min()
    if np.min(cluster)<0 or sum(1+row[-1] for row in calls)!=len(sp)-len(roots):
        raise ValueError("Lost lineage")
    return cluster,calls


def traverse(z,mode,shared):
    n = len(z["sp"])
    guide = model.postorder(z["lca"],int(z["sp"].max())+1)
    groups = np.arange(n,dtype=np.int32)
    found = []
    for g,w in model.panel(z):
        cluster,events = infer(guide,z["sp"][g],w,mode,shared)
        groups[g] = g[cluster]
        for u,v,gap,floor,value,copies in events:
            x = np.repeat(g[u],len(v))
            y = np.tile(g[v],len(u))
            found.append((packed(x,y,n),gap,floor,value,copies))
    calls,gap,floor,weight,copies = zip(*found,strict=True)
    k = np.concatenate(calls)
    count = np.array(list(map(len,calls)))
    order = np.argsort(k)
    keys = k[order]
    a,b = np.divmod(keys,n)
    if (np.any(np.diff(keys)<=0) or np.any(z["sp"][a]==z["sp"][b])
            or np.any(groups[a]!=groups[b])):
        raise ValueError("Invalid co-ortholog")
    measure = [np.repeat(x,count)[order] for x in (gap,floor,weight,copies)]
    return dict(lineage=groups,keys=keys,gap=measure[0],floor=measure[1],affinity=measure[2],
                copies=measure[3],direct=contains(z["keys"],keys),
                tree=contains(z["tree"],keys),rbh=contains(z["rbh"],keys))


def run(name,dest):
    model.prior.validate()
    if sum(float(r["max_gain"]) for r in rows(HERE/"R403_copies.tsv")
           if r["axis"]=="outside" and r["level"]=="1")<.010:
        raise ValueError("Insufficient capacity")
    dest.mkdir()
    clock,stats = {},[]
    with timed(clock,"load"):
        stamp,z = model.inputs(name)
    for kind,(mode,shared) in METHODS.items():
        with timed(clock,kind):
            result = traverse(z,mode,shared)
            np.savez_compressed(dest/(kind+".npz"),**result)
            stats.append(dict(method=kind,calls=len(result["keys"]),
                    **{k:int(result[k].sum()) for k in ("direct","tree","rbh")},
                    recruited=int((result["copies"]>0).sum()),
                    with_margin=int((result["gap"]>=.1).sum()),
                    intact=int((result["floor"]>=.1).sum())))
    table(dest/"inference.tsv",stats)
    write(dest/"verified.json",dict(dataset=name,clock=clock,code=digest(__file__),input=stamp,
          job=os.environ["SLURM_JOB_ID"],model=digest(model.__file__),
          files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
