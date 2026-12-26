"""R392. Symmetric per-pair evidence from rooted gene trees, without benchmark data."""
from itertools import combinations
import os
import sys

import dendropy
import numpy as np
import calibration_trees as design
from common import HERE, REC, digest, read, timed, write
from panel import rows
from partial_review import source
from reference import contains
from report import table

FIELDS = ("species_consistent","overlap_fraction","local_density","relative_span","node_support",
          "child_balance","edge_balance","stem_support_low","stem_support_high","edge_distance",
          "path_asymmetry","tip_max","tip_min","length_asymmetry","terminal_max","terminal_min",
          "copy_margin_low","copy_margin_high","own_margin_low","own_margin_high",
          "competition_count","own_copy_count","path_depth_fraction","node_depth_fraction",
          "clade_copy_balance","clade_occupancy_low","clade_occupancy_high")


def ratio(a, b):
    return np.divide(a,b,out=np.zeros_like(a,dtype=float),where=np.asarray(b)>0)


def geometry(tree, ids, sp):
    # Dense only inside one size-bounded family. Fill each MRCA block once.
    n = len(ids)
    nodes = list(tree.preorder_node_iter())
    if (not tree.is_rooted or len(sp)!=n or n>1000 or
        sorted(ids.values())!=list(range(n)) or sorted(v.taxon.label for v in tree.leaf_node_iter())!=sorted(ids)):
        raise ValueError("Tree mismatch or too large")
    depth = np.zeros(len(nodes))
    step = np.zeros(len(nodes),int)
    stem = np.zeros(len(nodes))
    support = np.ones(len(nodes))
    index = {v:i for i,v in enumerate(nodes)}
    taxa, leaves = {}, {}
    ends = np.empty(n,int)
    ancestor = np.full((n,n),-1,np.int32)
    stats = np.zeros((len(nodes),9))
    total = len(set(sp))
    for i, v in enumerate(nodes):
        if v.parent_node is not None:
            j = index[v.parent_node]
            stem[i] = max(0.,float(v.edge_length or 0.))
            depth[i] = depth[j]+stem[i]
            step[i] = step[j]+1
        if not v.is_leaf():
            support[i] = -1. if v.label is None else float(v.label)
            if not -1<=support[i]<=1:
                raise ValueError("Unexpected branch support")
    for v in tree.postorder_node_iter():
        i = index[v]
        if v.is_leaf():
            g = ids[v.taxon.label]
            ends[g] = i
            taxa[v] = {sp[g]}
            leaves[v] = [g]
            continue
        children = list(v.child_node_iter())
        leaves[v] = [g for c in children for g in leaves[c]]
        taxa[v] = set.union(*(taxa[c] for c in children))
        # No arbitrary binary resolution. The production reconciliation
        # classifies all child pairs at a multifurcation as a single event.
        for l,r in combinations(children,2):
            ancestor[np.ix_(leaves[l],leaves[r])] = i
            ancestor[np.ix_(leaves[r],leaves[l])] = i
        sizes = [len(leaves[c]) for c in children]
        widths = [len(taxa[c]) for c in children]
        occupancies = [s/w for s,w in zip(widths,sizes,strict=True)]
        edges = [stem[index[c]] for c in children]
        support_values = [support[index[c]] for c in children]
        overlap = (sum(widths)-len(taxa[v]))/max(1,sum(widths)-max(widths))
        stats[i] = (overlap,len(taxa[v])/len(leaves[v]),len(taxa[v])/total,
                   min(sizes)/max(sizes),min(edges)/max(1e-12,max(edges)),
                   min(support_values),max(support_values),min(occupancies),max(occupancies))
    if (ancestor<0).sum()!=n:
        raise ValueError("Incomplete tree")
    heights = depth[ends]
    distances = np.maximum(heights[:,None]+heights-2*depth[ancestor],0)
    np.fill_diagonal(distances,np.inf)
    return ancestor,stats,distances,heights,depth,stem,support,step,ends


def contrast(distances, sp, x, y):
    # Contrast an x-y branch path with the nearest *other* leaf in y's taxon.
    _, code, counts = np.unique(sp,return_inverse=True,return_counts=True)
    n = len(sp)
    closest = np.full((n,len(counts)),np.inf)
    runner = closest.copy()
    for j in range(len(counts)):
        d = distances[:,code==j]
        if d.shape[1]>1:
            best = np.partition(d,1,axis=1)
            closest[:,j], runner[:,j] = best[:,0],best[:,1]
        else:
            closest[:,j] = d[:,0]
    def side(a,b):
        v = closest[a,code[b]]
        rival = np.where(v==distances[a,b],runner[a,code[b]],v)
        seen = np.isfinite(rival)
        rival = np.where(seen,rival,0.)
        margin = ratio(rival-distances[a,b],rival+distances[a,b])
        same = closest[a,code[a]]
        has = np.isfinite(same)
        same = np.where(has,same,0.)
        own = ratio(same-distances[a,b],same+distances[a,b])
        return np.where(seen,margin,1.), np.where(has,own,1.), seen, has
    a,b,c,d = side(x,y)
    e,f,g,h = side(y,x)
    return (np.minimum(a,e),np.maximum(a,e),np.minimum(b,f),np.maximum(b,f),
            c.astype(float)+g,d.astype(float)+h)


def features(rooted, names, sp, lengths, pairs, high):
    if len(pairs)==0:
        return np.empty((0,len(FIELDS)),np.float32)
    model = dendropy.Tree.get(data=rooted,schema="newick",preserve_underscores=True)
    ids = {k:i for i,k in enumerate(names)}
    if len(ids)!=len(names) or np.min(lengths)<=0:
        raise ValueError("Invalid names or lengths")
    anc,stats,dist,heights,depth,stem,conf,step,ends = geometry(model,ids,sp)
    x,y = pairs.T
    lca = anc[x,y]
    if np.any(x==y) or np.any(sp[x]==sp[y]) or np.any(stats[lca,0]>0):
        raise ValueError("Not a positive-paralogy pair")
    overlap,density,span,balance,edges,lower,upper,occ1,occ2 = stats[lca].T
    d = dist[x,y]
    scale = np.median(dist[np.isfinite(dist)])
    left,right = heights[x]-depth[lca],heights[y]-depth[lca]
    term1,term2 = stem[ends[x]],stem[ends[y]]
    z = np.column_stack((high,overlap,density,span,conf[lca],balance,edges,lower,upper,
        ratio(d,d+scale),ratio(abs(left-right),d),ratio(np.maximum(left,right),scale+np.maximum(left,right)),
        ratio(np.minimum(left,right),scale+np.minimum(left,right)),
        abs(lengths[x]-lengths[y])/np.maximum(lengths[x],lengths[y]),
        ratio(np.maximum(term1,term2),d),ratio(np.minimum(term1,term2),d),*contrast(dist,sp,x,y),
        ratio(2*step[lca],step[ends[x]]+step[ends[y]]),ratio(depth[lca],depth.max()),
        np.minimum(occ1,occ2)/np.maximum(occ1,occ2),occ1,occ2))
    if (z.shape!=(len(x),len(FIELDS)) or not np.isfinite(z).all() or np.abs(z).max()>2.00001):
        raise ValueError("Invalid geometry")
    return z.astype(np.float32)


def extract(folder, stamps, d, seqs, sp, records, calls):
    if len(stamps)!=len(records):
        raise ValueError("No tree roster")
    family = calls["family"]
    a,b = np.divmod(calls["pairs"],d.n)
    if np.any(family[a]!=family[b]) or np.any(family[a]<0) or np.any(np.diff(calls["pairs"])<=0):
        raise ValueError("Malformed pair set")
    chunks, counts = [],[]
    for j, genes in enumerate(records):
        label = f"Family{j:07d}"
        m = np.flatnonzero(family[a]==j)
        names = [d.names[g] for g in genes]
        active = design.tree.pipeline.family_requires_reconciliation(names,sp)
        counts.append(dict(index=j,active=active,size=len(genes),n_pairs=len(m)))
        if (not np.array_equal(np.flatnonzero(family==j),genes) or int(stamps[j]["index"])!=j
                or active != (stamps[j]["raw"]!="NA")):
            raise ValueError("Incorrect family roster")
        if not active:
            continue
        check = read(folder/"checkpoints"/(label+".json"))
        rooted = folder/"gene_trees"/(label+".rooted.nwk")
        if (check["raw_tree_sha256"]!=stamps[j]["raw"] or check["rooted_tree_sha256"]!=digest(rooted)
                or sorted(check["genes"])!=sorted(names)):
            raise ValueError("Tree input changed")
        pairs = np.searchsorted(genes,np.column_stack((a[m],b[m])))
        x = features(rooted.read_text(),names,np.array([sp[k] for k in names]),
                     np.array([len(seqs[k]) for k in names]),pairs,calls["high"][m])
        chunks.append((m,x))
    indices = np.concatenate([p[0] for p in chunks])
    order = np.argsort(indices)
    kept = indices[order]
    return dict(features=np.vstack([p[1] for p in chunks])[order],keys=calls["pairs"][kept],
                parent=family[a[kept]]), counts


def synthetic(size,i,folder,stamp,meta):
    cases, lock = design.inputs(size,i)
    if lock!=meta["lock"]:
        raise ValueError("Wrong training history")
    for item in cases:
        cond = item["condition"]
        d,seqs,sp,spec,groups,truth = design.layout(size,i,item)
        support = [r for r in rows(folder/"trees.tsv") if r["condition"]==cond]
        summary, = (r for r in rows(folder/"summaries.tsv") if r["condition"]==cond)
        path = folder / cond
        if digest(path/"calls.npz")!=summary["calls"] or digest(spec.path)!=summary["species_sha"]:
            raise ValueError("Wrong guide or pairs")
        with np.load(path/"calls.npz") as result:
            z, counts = extract(path,support,d,seqs,sp,groups,dict(result))
        labels = np.sort(np.array([min(d.ids[a],d.ids[b])*d.n+max(d.ids[a],d.ids[b])
                   for a,b in truth["ortholog_pairs"]],np.int64))
        z["labels"] = contains(labels,z["keys"])
        report = dict(taxa=size,draw=i,condition=cond,seed=item["seed"],calls=len(z["keys"]),
                      positives=int(z["labels"].sum()),negatives=int((~z["labels"]).sum()),
                      reference=len(labels),trees=sum(r["active"] for r in counts),receipt=stamp)
        yield z,report


def run(dest,size,i):
    design.validate()
    dest.mkdir()
    clock,results = {},[]
    with timed(clock,"extract"):
        tag = design.identify(size,i)
        root = REC/("results/R391-"+tag)
        provenance, = (q for q in rows(HERE/"R391_jobs.tsv") if q["dataset"]==tag)
        stamp = provenance["sha256"]
        previous = {r["dataset"]:r["sha256"] for r in rows(HERE/"R392_jobs.tsv")}
        if len(previous)!=7:
            raise ValueError("Original reader inventory mismatch")
        old = REC/("results/R392-"+tag)
        if tag in previous:
            source(old,previous[tag])
        for z, report in synthetic(size,i,root,stamp,source(root,stamp)):
            if tag in previous:
                with np.load(old/(report["condition"]+".npz")) as prior:
                    if set(z)!=set(prior.files) or any(not np.array_equal(z[k],prior[k]) for k in z):
                        raise ValueError("Changed results on a previously completed cohort")
            report["matched_prior"] = tag in previous
            np.savez_compressed(dest/(report["condition"]+".npz"),**z)
            results.append(report)
    table(dest/"cases.tsv",results)
    write(dest/"verified.json",dict(dataset=tag,job=os.environ["SLURM_JOB_ID"],fields=FIELDS,
          clock=clock,code=digest(__file__),files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1],*map(int,sys.argv[2:]))
