"""R567a/b: where sequence and species agree, group unresolved terminal observations."""
from collections import Counter
import os
import sys

from Bio import SeqIO
import dendropy
import numpy as np

import margin_capacity as mc
from common import REC, digest, read, timed, write
from panel import rows
from report import table

cm = mc.cm


def contracted(raw,sp,seq):
    """A group of identical, unresolved tips is treated as one sampled lineage."""
    tree = dendropy.Tree.get(data=raw,schema="newick",rooting="force-unrooted",preserve_underscores=True)
    tokens = {f"g{i:08d}":i for i in range(len(sp))}
    if (len(seq)!=len(tokens) or set(seq)!=set(tokens) or
            sorted(t.taxon.label for t in tree.leaf_node_iter())!=sorted(tokens)):
        raise ValueError("Incorrect FASTA/tree correspondence")
    units = {}
    merged = False
    for t in tree.postorder_node_iter():
        if t.is_leaf():
            units[t] = [tokens[t.taxon.label]]
            continue
        children = t.child_nodes()
        if len(children) == 2 or (t is tree.seed_node and len(children)==3):
            continue
        if t is tree.seed_node or len(children)<3 or not all(u.is_leaf() for u in children):
            return None,"unresolved"
        names = [u.taxon.label for u in children]
        if not seq[names[0]] or len({seq[k] for k in names})!=1:
            return None,"distinct_sequences"
        members = [tokens[k] for k in names]
        if len(set(sp[members]))!=1:
            return None,"distinct_species"
        for child in children:
            del units[child]
        units[t] = sorted(members)
        merged = True
    if not merged:
        raise ValueError("Expected unresolved input")
    if len(units)<3:
        return None,"too_small"
    if sorted(i for members in units.values() for i in members)!=list(range(len(sp))):
        raise ValueError("Inconsistent observation grouping")
    ids = {u:i for i,u in enumerate(units)}
    for u in tree.preorder_node_iter():
        if not u.is_leaf() and u not in units:
            ids[u] = len(ids)
    edges = [(ids[u],ids[u.parent_node]) for u in ids if u.parent_node]
    if tree.seed_node.num_child_nodes()==2:
        root = ids[tree.seed_node]
        edges = [(i,j) for i,j in edges if root not in (i,j)]
        edges.append(tuple(ids[c] for c in tree.seed_node.child_nodes()))
        edges = [(a-int(a>root),b-int(b>root)) for a,b in edges]
    representative = np.array([a[0] for a in units.values()])
    reverse = np.full(len(sp),-1,np.int64)
    for k,members in enumerate(units.values()):
        reverse[members] = k
    if np.any(reverse<0) or not np.array_equal(sp[representative[reverse]],sp):
        raise ValueError("Inconsistent species projection")
    return (edges,representative,reverse),"contracted"


def expand(guide,sp,grouped,ids,n):
    edges,rep,rev = grouped
    plan = cm.model.build(guide,sp[rep],edges)
    minimum = np.minimum.reduce([cm.model.marginal(plan,d,l)[0] for d,l in cm.model.TURNOVER])
    a,b = np.nonzero(np.triu(minimum[rev[:,None],rev[None,:]]>=.5,1))
    if np.any(sp[a]==sp[b]):
        raise ValueError("Unexpected within-species calls")
    keys = np.minimum(ids[a],ids[b])*n+np.maximum(ids[a],ids[b])
    return keys,minimum[rev[a],rev[b]]


def new_signals(d,domain,previous,track,source):
    inventory,tree,species,_,stamp = cm.prepare(d,domain)
    if stamp!=source:
        raise ValueError("Tree source changed")
    guide,lookup = cm.guide_indices(tree)
    sp = cm.assignment(d,lookup,species)
    genes = np.zeros(d.n,bool)
    keys,mass,summary = [],[],[]
    product = {}
    for (label,block,ids,raw),row in zip(inventory,track,strict=True):
        if (label!=row["source"] or block!=int(row["block"]) or len(ids)!=int(row["genes"])
                or genes[ids].any() or row["resolved"] not in ("True","False")):
            raise ValueError("Changed roster")
        genes[ids] = True
        if row["resolved"]=="True":
            continue
        folder = raw.parent.parent
        if folder not in product:
            product[folder] = {int(r["block"]):r["inputs"] for r in rows(folder/"products.tsv")}
        file = folder/"candidate_fastas"/(raw.name.split(".")[0]+".faa")
        if digest(file)!=product[folder][block]:
            raise ValueError("Different tree input")
        seq = {r.id:str(r.seq) for r in SeqIO.parse(file,"fasta")}
        grouped,reason = contracted(raw.read_text(),sp[ids],seq)
        emitted,duplicates = 0,0
        if grouped:
            k,w = expand(guide,sp[ids],grouped,ids,d.n)
            keys.append(k)
            mass.append(w)
            emitted,duplicates = len(k),len(ids)-len(grouped[1])
        summary.append(dict(source=label,block=block,state=reason,observations=len(ids),
                         compressed=duplicates,added=emitted))
    if not np.array_equal(genes,previous["active"]):
        raise ValueError("Different domain")
    key,weight = cm.giant.evidence.merge([previous["keys"]]+keys,[previous["weight"]]+mass)
    return dict(keys=key,weight=weight,active=genes),summary


def run(ds,dest,domain):
    cm.ct.ft.validate()
    dest.mkdir()
    clock = {}
    with timed(clock,"inputs"):
        d = cm.ct.scope.ContextInput(ds)
        previous,stamp = mc.state(d,domain)
        label = {"core":"R564a","giant":"R564b"}[domain]
        folder = REC/f"results/{label}-{d.name}"
        prior = read(folder/"verified.json")
        track = list(rows(folder/"families.tsv"))
    with timed(clock,"infer"):
        result,summary = new_signals(d,domain,previous,track,prior["source"])
        count = Counter(r["state"] for r in summary)
        size = sum(r["added"] for r in summary)
        if size!=len(result["keys"])-len(previous["keys"]):
            raise ValueError("Additional calls missing")
        totals = dict(domain=domain,total=len(track),unresolved=len(summary),
                  contracted=count["contracted"],mixed=count["distinct_species"],
                  different=count["distinct_sequences"],other=count["too_small"]+count["unresolved"],
                  genes=sum(r["observations"] for r in summary),
                  compressed=sum(r["compressed"] for r in summary),added=size,
                  final=len(result["keys"]))
        print(totals,flush=True)
        np.savez_compressed(dest/"weights.npz",**result)
        table(dest/"totals.tsv",[totals])
        if summary:
            table(dest/"unresolved.tsv",summary)
    cm.ct.ft.validate()
    write(dest/"verified.json",dict(dataset=ds,domain=domain,job=os.environ["SLURM_JOB_ID"],clock=clock,
        source=prior["source"],original=stamp,code=digest(__file__),engine=digest(cm.model.__file__),
        files={f.name:digest(f) for f in dest.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2],sys.argv[3])
