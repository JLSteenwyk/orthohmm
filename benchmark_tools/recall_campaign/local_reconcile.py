"""R406: exact weak-edge refinement, zero-contraction replay, no reference labels."""
from collections import Counter
import os
import sys

import dendropy
import numpy as np

import hierarchy as model
import local_resolution as solve
from orthohmm.phylogeny import capture_gene_branch_support,restore_gene_branch_support
from orthohmm.phylogeny_pipeline import _gene_tokens
from calibration_real import LABELS
from common import HERE,REC,WORKING,digest,frozen,read,timed,write
from panel import rows
from partial_review import source
from reference import contains,packed
from report import table

VARIANTS = {"weak70_d1":(.70,1),"weak70_d2":(.70,2),"weak90_d1":(.90,1),"weak90_d2":(.90,2)}


def parse(base,i,ids):
    stem = f"Family{i:07d}"
    check = read(base/"checkpoints"/(stem+".json"))
    raw = base/"gene_trees"/(stem+".raw.nwk")
    rooted = base/"gene_trees"/(stem+".rooted.nwk")
    if (digest(raw)!=check["raw_tree_sha256"] or digest(rooted)!=check["rooted_tree_sha256"]
            or sorted(ids)!=sorted(check["genes"])):
        raise ValueError("Changed topology")
    unrooted = dendropy.Tree.get(path=raw,schema="newick",preserve_underscores=True,rooting="force-unrooted")
    tokens = _gene_tokens(tuple(ids))
    for leaf in unrooted.leaf_node_iter():
        leaf.taxon.label = tokens[leaf.taxon.label]
    support = capture_gene_branch_support(unrooted)
    tree = dendropy.Tree.get(path=rooted,schema="newick",preserve_underscores=True)
    if not tree.is_rooted:
        raise ValueError("Missing root")
    restore_gene_branch_support(tree,support)
    return tree,check


def flatten(calls,genes,n):
    # Local dense block bounded by 1,000^2 entries, never database-wide.
    a = np.zeros((len(genes),len(genes)),np.uint8)
    ids = {g:i for i,g in enumerate(genes)}
    for x,y,bits in calls:
        idx = np.ix_([ids[g] for g in x],[ids[g] for g in y])
        a[idx] = bits
    i,j = np.nonzero(a)
    g = np.asarray(genes)
    keys = packed(g[i],g[j],n)
    order = np.argsort(keys)
    return keys[order],a[i,j][order]


def forest(name,z,names,depth):
    n = len(names)
    for tag in LABELS[name]:
        base = REC/f"results/{tag}-{name}"
        job, = (r for r in rows(HERE/(tag+"_jobs.tsv")) if r["dataset"]==name)
        source(base,job["sha256"])
        cases = read(base/"records.json")
        with np.load(base/"calls.npz") as stored:
            groups,all_keys = stored["family"],stored["pairs"]
        census = groups[all_keys//n]
        for i,genes in enumerate(cases):
            if not np.array_equal(np.flatnonzero(groups==i),genes):
                raise ValueError("Changed family roster")
            baseline = all_keys[census==i]
            meta = dict(tag=tag,index=i,genes=len(genes),before=len(baseline))
            file = base/"gene_trees"/f"Family{i:07d}.raw.nwk"
            if not file.exists():
                # No MSA/tree on a genuine bypass. Pass complete cross-species calls through.
                sp = z["sp"][genes]
                g = np.array(genes)
                a,b = np.triu_indices(len(g),1)
                full = packed(g[a],g[b],n)[sp[a]!=sp[b]]
                if not np.array_equal(np.sort(full),baseline) or len(genes)!=len(np.unique(sp)):
                    raise ValueError("Unexpected bypass")
                yield meta,None,None,genes,baseline
                continue
            ids = {names[g]:g for g in genes}
            tree,check = parse(base,i,ids)
            calls,info = solve.reconcile(tree,ids,z["sp"],z["lca"],depth,0,1)
            replay,flags = flatten(calls,genes,n)
            if info["weak"] or not np.array_equal(replay,baseline) or np.any(flags<3):
                raise ValueError(f"Zero-contraction mismatch {name}/{tag}/{i}")
            meta.update(raw=check["raw_tree_sha256"],rooted=check["rooted_tree_sha256"])
            yield meta,tree,ids,genes,baseline


def run(name,dest):
    model.prior.validate()
    dest.mkdir()
    clock,inventory,statistics = {},[],[]
    with timed(clock,"inputs"):
        stamp,z = model.inputs(name)
        col = frozen(name)/"out"/WORKING/"high_sensitivity_checkpoint/gene_names.txt"
        names = col.read_text().splitlines()
        if len(names)!=len(z["sp"]) or len(set(names))!=len(names):
            raise ValueError("Gene order mismatch")
        post = model.postorder(z["lca"],int(z["sp"].max())+1)
        depth = [0]*len(z["lca"])
        for node,children in reversed(post):
            for c in children:
                depth[c] = depth[node]+1
    found = {k:[] for k in VARIANTS}
    counter = {k:Counter() for k in VARIANTS}
    before = []
    with timed(clock,"optima"):
        for meta,tree,ids,genes,prior in forest(name,z,names,depth):
            before.append(prior)
            inventory.append(meta)
            for label,(threshold,penalty) in VARIANTS.items():
                if tree is None:
                    result = (prior,np.full(len(prior),7,np.uint8))
                else:
                    calls,info = solve.reconcile(tree,ids,z["sp"],z["lca"],depth,threshold,penalty)
                    result = flatten(calls,genes,len(names))
                    counter[label].update(info)
                found[label].append(result)
            if len(before)%100==0:
                print("checked",len(before),flush=True)
    original = np.sort(np.concatenate(before))
    if not np.array_equal(original,z["tree"]):
        raise ValueError("Incomplete baseline")
    table(dest/"trees.tsv",inventory)
    with timed(clock,"save"):
        for label,parts in found.items():
            keys,flags = [np.concatenate(c) for c in zip(*parts,strict=True)]
            order = np.argsort(keys)
            keys,flags = keys[order],flags[order]
            x,y = np.divmod(keys,len(names))
            if np.any(np.diff(keys)<=0) or np.any(z["sp"][x]==z["sp"][y]):
                raise ValueError("Repeated or within-species pair")
            old = contains(original,keys)
            np.savez_compressed(dest/(label+".npz"),keys=keys,flags=flags,old=old,
                                direct=contains(z["keys"],keys),rbh=contains(z["rbh"],keys))
            statistics.append(dict(variant=label,parents=len(before),**counter[label],
                original=len(original),possible=len(keys),certain=int((flags>=3).sum()),
                strict=int((flags==7).sum()),unanimous_new=int(((flags>=3)&~old).sum()),
                unanimous_kept=int(((flags>=3)&old).sum()),not_possible=len(original)-int(old.sum())))
    table(dest/"changes.tsv",statistics)
    write(dest/"verified.json",dict(dataset=name,job=os.environ["SLURM_JOB_ID"],clock=clock,
        code=digest(__file__),dp=digest(solve.__file__),input=stamp,
        files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
