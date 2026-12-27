"""Order-independent scientific records for R783. Always map back before sorting."""
import csv
from hashlib import sha256
import json

import numpy as np

from simulate_check import canonical
import standalone_check as src


def packed(keys,weights):
    if not np.isfinite(weights).all():
        raise ValueError("Invalid score")
    x = np.empty(len(keys),dtype=[("pair","<i8"),("score","<f8")])
    x["pair"],x["score"] = keys,weights
    x.sort(order="pair")
    if np.any(x["pair"][1:]==x["pair"][:-1]):
        raise ValueError("Duplicate key")
    return sha256(x).hexdigest()


def graph(out,genes,owners):
    root = out/src.CHECKPOINT
    names = (root/"gene_names.txt").read_text().splitlines()
    if len(names)!=len(genes) or set(names)!=set(genes) or set(names)!=set(owners):
        raise ValueError("Unexpected search inventory")
    species,q,t,s = (np.load(root/(f+".npy"),allow_pickle=False) for f in src.SEARCH)
    width = len(names)
    if (len(species)!=width or len({(owners[g],j) for g,j in zip(names,species)})!=len(set(species))
            or len(set(species))!=len(set(owners.values()))):
        raise ValueError("Mismatched taxon assignment")
    if q.ndim!=1 or q.shape!=t.shape or t.shape!=s.shape or any(
            np.any((a<0)|(a>=width)) for a in (q,t)):
        raise ValueError("Invalid hit vector")
    pos = {name:j for j,name in enumerate(sorted(genes.values()))}
    idx = np.array([pos[genes[name]] for name in names],dtype=np.int64)
    hits = packed(idx[q]*width+idx[t],s)
    keys,weights = [],[]
    with (out/src.EDGES).open() as f:
        for a,b,w in csv.reader(f,delimiter="\t"):
            left,right = sorted((pos[genes[a]],pos[genes[b]]))
            keys.append(left*width+right)
            weights.append(float(w))
    return dict(hits=hits,edges=packed(keys,np.asarray(weights)))


def partition(groups,genes):
    parts = [sorted(genes[g] for g in group) for group in groups]
    all_genes = [g for group in parts for g in group]
    if (set(all_genes)!=set(genes.values()) or len(all_genes)!=len(genes)
            or not parts or not all(parts)):
        raise ValueError("Not a complete partition")
    return canonical(sorted(parts))


def topology(text,rename,rooted):
    import dendropy
    tree = dendropy.Tree.get(data=text,schema="newick",preserve_underscores=True)
    leaves = frozenset(rename.values())
    if {t.taxon.label for t in tree.leaf_node_iter()}!=set(rename):
        raise ValueError("Tree leaf set mismatch")
    clades,splits = {},set()
    for node in tree.postorder_node_iter():
        group = (frozenset([rename[node.taxon.label]]) if node.is_leaf()
                 else frozenset.union(*(clades[v] for v in node.child_node_iter())))
        clades[node] = group
        if not rooted:
            group = min((group,leaves-group),key=lambda g:(len(g),sorted(g)))
        if 1<len(group)<len(leaves):
            splits.add(tuple(sorted(group)))
    return (sorted(leaves),sorted(splits))


def phylogeny(out,genes,taxa):
    from Bio.SeqIO.FastaIO import SimpleFastaParser
    path = out/src.PHY
    groups = (out/src.WORK/"phylogeny_candidate_superfamilies.txt").read_text().splitlines()
    candidates = partition([r.split() for r in groups],genes)
    guide = canonical(topology((out/src.TREE).read_text(),taxa,True))
    aligned,raw,rooted,events = [],[],[],[]
    for p in sorted((path/"gene_trees").glob("*.raw.nwk")):
        family = p.name.removesuffix(".raw.nwk")
        checkpoint = json.loads((path/"checkpoints"/(family+".json")).read_text())
        members = {k:genes[k] for k in sorted(checkpoint["genes"])}
        labels = {f"g{i:08d}":x for i,x in enumerate(members.values())}
        with (path/"alignments"/(family+".faa")).open() as f:
            rows = [(labels[k],seq.upper()) for k,seq in SimpleFastaParser(f)]
        if len(rows)!=len(labels) or {g for g,_ in rows}!=set(labels.values()):
            raise ValueError("Incomplete alignment")
        aligned.append(sorted(rows))
        raw.append(topology(p.read_text(),labels,False))
        root = path/"gene_trees"/(family+".rooted.nwk")
        rooted.append(topology(root.read_text(),members,True))
    with (out/src.EVENTS).open() as f:
        for r in csv.DictReader(f,delimiter="\t"):
            events.append((sorted(genes[g] for g in r["genes"].split(",")),r["event"],
                           r["pair_event"],r["event_confidence"]))
    return dict(candidates=candidates,guide=guide,aligned=canonical(sorted(aligned)),
                unrooted=canonical(sorted(raw)),rooted=canonical(sorted(rooted)),
                events=canonical(sorted(events)))


def recover(out,mode,remap,owners,groups,calls):
    genes,taxa = ({v:k for k,v in remap[f].items()} for f in ("genes","taxa"))
    keys = graph(out,genes,owners)
    if mode=="phy":
        keys.update(phylogeny(out,genes,taxa))
    keys["partition"] = partition(groups,genes)
    restored = [[genes[g] for g in row] for row in groups]
    back = {tuple(sorted((genes[a],genes[b]))) for a,b in calls}
    if len(back)!=len(calls):
        raise ValueError("Nonunique pairs")
    keys["calls"] = canonical(sorted(back))
    return keys,restored,back
