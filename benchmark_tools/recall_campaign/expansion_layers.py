"""R756. Replay recorded node decisions before root and satellite filtering."""
from array import array
from collections import defaultdict
import hashlib
from itertools import combinations, groupby, product
import os
import sys

import numpy as np

import expansion_cross as cross
from expansion_outcomes import dataset, read_phy, phy, src, yeast, Outcome
from common import ARCHIVE, PHY, REC, WORKING, digest, equivalent, frozen, labels, read, read_groups, write
from panel import rows
from report import table


SOURCES = ("R660","R663","R664","R661")
LAYERS = ("events","root_only","delivered")
PRF = ("precision","recall","f1")
COUNTS = ("tp","fp","fn")


def partition(nodes,ids,species):
    """Return maximal clades without a root overlap and all non-overlap calls."""
    active,children = {},defaultdict(list)
    calls = []
    nested = 0
    root = None
    used = set()
    for row in nodes:
        key,parent = row["node_id"],row["parent_node_id"]
        if key in used or root is not None:
            raise ValueError("Invalid node order")
        used.add(key)
        if not parent:
            root = key
        else:
            children[parent].append(key)
        if row["event"]=="leaf":
            if row["genes"]!=key or children.pop(key,[]):
                raise ValueError("Wrong leaf")
            i = ids[key]
            active[key] = ([i],{species[i]},False,[[i]])
            continue
        sub = [active.pop(k) for k in children.pop(key)]
        genes = [i for item in sub for i in item[0]]
        if len(sub)<2 or sorted(genes)!=sorted(ids[g] for g in row["genes"].split(",")):
            raise ValueError("Changed descendant set")
        tips = set().union(*(v[1] for v in sub))
        overlap = set().union(*(x[1]&y[1] for x,y in combinations(sub,2)))
        at_root = row["species_tree_node"]=="S0000"
        split = (at_root and bool(overlap)) or any(v[2] for v in sub)
        if len(overlap)!=int(row["species_overlap_count"]) or bool(overlap)!=(row["pair_event"]=="duplication"):
            raise ValueError("Wrong positive-paralogy rule")
        if not overlap:
            if split and (not at_root or row["pair_event"]!="uncertain" or row["event_confidence"]!="medium"
                          or row["mapping_conflict"]!="true"):
                raise ValueError("Unexpected event across root groups")
            for x,y in combinations(sub,2):
                calls.extend(product(x[0],y[0]))
                if split:
                    nested += len(x[0])*len(y[0])
        roots = [part for child in sub for part in child[3]] if split else [genes]
        active[key] = (genes,tips,split,roots)
    if root is None or children or set(active)!={root}:
        raise ValueError("Disconnected node table")
    return active[root][3],calls,nested


def replay(path,origin,d):
    pending = groupby(rows(path),key=lambda r:r["source_family"])
    key,nodes = next(pending,(None,None))
    pairs = array("q")
    roots = []
    nested = trees = affected = families = 0
    for i,genes in enumerate(read_groups(origin,d.ids)):
        families += 1
        sp = {d.sp[g] for g in genes}
        if len(sp)>1 and len(sp)<len(genes):
            if key!=f"Family{i:07d}":
                raise ValueError(("Noncanonical family order",key,i))
            parts,calls,removed = partition(nodes,d.ids,d.sp)
            if sorted(v for part in parts for v in part)!=sorted(genes):
                raise ValueError("Changed family")
            trees += 1
            nested += removed
            affected += int(removed>0)
            roots.extend(parts)
            key,nodes = next(pending,(None,None))
        else:
            roots.append(genes)
            calls = combinations(genes,2) if len(sp)>1 else ()
        pairs.extend((a*d.n+b if a<b else b*d.n+a) for a,b in calls)
    if key is not None:
        raise ValueError("Extra node rows")
    packed = np.frombuffer(pairs,dtype=np.int64)
    packed.sort()
    if np.any(packed[1:]<=packed[:-1]):
        raise ValueError("Duplicate raw pair")
    return labels(roots,d.n),packed,dict(families=families,trees=trees,spanning_families=affected,
                                        nested_uncertain=nested)


def policy(expanded,pre,post,raw,emitted,stats,manifest):
    # Refined groups must subdivide, not connect, the pre-constraint roots.
    a,b = np.divmod(raw,len(pre))
    owner = np.full(post.max()+1,-1,dtype=int)
    owner[post] = pre
    inside = pre[a]==pre[b]
    keep = post[a]==post[b]
    matched = raw[inside]
    ctl = manifest["results"]
    rules = manifest.get("membership_reconciliation")
    before = len(np.unique(pre))
    after = len(np.unique(post))
    if (not np.array_equal(owner[post],pre) or np.any(keep&~inside)
            or np.count_nonzero(~inside)!=stats["nested_uncertain"]
            or ctl["candidate_families"]!=stats["families"] or ctl["reconciled_families"]!=stats["trees"]
            or after!=ctl["root_hogs"] or len(emitted)!=ctl["ortholog_pairs"]):
        raise ValueError("Inconsistent membership or call count")
    if expanded:
        if (not rules or rules["ortholog_pairs_removed"]!=len(raw)-len(emitted)
                or rules["root_hogs_added"]!=after-before or not np.array_equal(raw[keep],emitted)):
            raise ValueError("Expanded policy failed")
    elif rules or not equivalent(pre,post) or not np.array_equal(raw,emitted):
        raise ValueError("Original policy failed")
    record = dict(**stats,event_roots=before,delivered_roots=after,event_pairs=len(raw),
                  root_only_pairs=len(matched),delivered_pairs=len(emitted),
                  removed_by_detachment=int(np.count_nonzero(inside&~keep)),
                  outside_delivered_roots=0 if expanded else stats["nested_uncertain"],
                  event_hash=hashlib.sha256(raw).hexdigest(),root_hash=hashlib.sha256(matched).hexdigest(),
                  delivered_hash=hashlib.sha256(emitted).hexdigest())
    return record,matched


def pillars(d,groups,refs,universe):
    data = defaultdict(list)
    for i,g in enumerate(groups):
        data[str(g)].append(d.names[i])
    summary = yeast.score_groups(data,refs,universe)
    records = sorted(summary["records"],key=lambda r:r["pillar"])
    ts = np.array([[v[k] for k in COUNTS] for v in records],float)
    return dict(**summary["metrics"],**summary["counts"]),ts


def estimates(d,groups,calls,refset):
    if d.name=="ygob":
        summary,counts = pillars(d,groups,*refset)
        yield "YGOB",summary,counts
        return
    for ref in d.refs:
        result = Outcome(ref,pairs=calls) if ref.qfo else Outcome(ref,groups=groups)
        yield ref.name,result.summary,None if ref.name in ("VGNC","TreeFam-A") else result.counts


def products(d,job):
    expanded = job in ("R664","R661")
    branch = "expanded" if expanded else "original"
    script = cross.guides.__file__ if job in ("R663","R664") else phy.__file__
    where = REC/f"results/{job}-{d.name}/out"/PHY
    final,calls,receipt = read_phy(d,job,branch,script)
    manifest = read(where/"provenance_manifest.json")
    source = (frozen(d.name)/"out"/WORKING/src.CANDIDATES if expanded else
              frozen(d.name,"seq")/"out"/WORKING/src.CLUSTERS)
    pin = phy.spec(d.name)["candidate_sha" if expanded else "seed_sha"]
    if digest(source)!=pin or manifest["input_cluster_sha256"]!=pin:
        raise ValueError("Wrong starting partition")
    pre,raw,stats = replay(where/phy.FILES[3],source,d)
    audit,matched = policy(expanded,pre,final,raw,calls,stats,manifest)
    return dict(source_sha=receipt,**audit),[(pre,raw),(pre,matched),(final,calls)]


def run(name):
    ds = name.split("-")[1]
    root = REC/"results"/name
    root.mkdir()
    d = dataset(ds)
    refset = yeast.ygob.preflight(ARCHIVE)[-2:] if ds=="ygob" else None
    metrics,stages,units = [],[],{}
    for cell,job in zip(cross.CELLS,SOURCES,strict=True):
        stage,layers = products(d,job)
        stages.append(dict(cell=cell,arm=job,**stage))
        for layer,(groups,calls) in zip(LAYERS,layers,strict=True):
            for endpoint,values,matrix in estimates(d,groups,calls,refset):
                metrics.append(dict(cell=cell,layer=layer,endpoint=endpoint,
                                    **{k:values[k] for k in PRF+COUNTS}))
                if layer=="root_only" and matrix is not None:
                    units[cell] = matrix
        print(cell,stage["event_pairs"],stage["root_only_pairs"],stage["delivered_pairs"],flush=True)
        del layers
    if set(units)!=set(cross.CELLS):
        raise ValueError("Missing family counts")
    np.savez_compressed(root/"units.npz",**units)
    table(root/"scores.tsv",metrics)
    table(root/"policy.tsv",stages)
    write(root/"verified.json",dict(job=os.environ["SLURM_JOB_ID"],dataset=ds,script=digest(__file__),
          files={k:digest(root/k) for k in ("scores.tsv","policy.tsv","units.npz")}))


if __name__=="__main__":
    run(sys.argv[1])
