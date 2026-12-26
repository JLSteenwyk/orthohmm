"""R430. Branch uncertainty in existing R139 phylogenetic families, before any scoring."""
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
import hashlib
import multiprocessing
import os
import sys

import dendropy
import numpy as np
import local_reconcile as local
from orthohmm import phylogeny_pipeline as pp
from common import HERE,REC,WORKING,PHY,task_cpus,read,timed,write,digest,labels,read_groups
from panel import rows
from report import table
from reference import contains
from screen_combine import cache
from teacher_data import Input
from stress_cli import validate

TESTS = {"unchanged":(0.,1),**local.VARIANTS}


def project(keys,bits,root):
    a,b = divmod(keys,len(root))
    identical = root[a]==root[b]
    return keys[identical],bits[identical]


def check_alternative(data,events,root):
    if not np.array_equal(events["keys"],data["keys"]):
        raise ValueError("Missing events")
    keep = data["unchanged"]>0
    if (not np.array_equal(keep,events["codes"]<=2) or
            not np.array_equal(data["unchanged"]==7,events["codes"]==1)):
        raise ValueError("Reconciliation is not identical")
    a,b = divmod(data["keys"],len(root))
    if np.any(root[a]!=root[b]) or np.any(np.diff(data["keys"])<=0):
        raise ValueError("Unexpected pair coordinates")


def support(tree,path):
    prior = dendropy.Tree.get(path=path,schema="newick",preserve_underscores=True)
    changed,measured,total = 0,0,0
    for v,w in zip(tree.preorder_node_iter(),prior.preorder_node_iter(),strict=True):
        if v.is_leaf()!=w.is_leaf():
            raise ValueError("Topology changed")
        if v.is_leaf():
            if v.taxon.label!=w.taxon.label:
                raise ValueError("Mismatched root")
        elif v.parent_node is not None and v.parent_node is not tree.seed_node:
            total += 1
            measured += v.label is not None
            a,b = (float(u.label) if u.label is not None else None for u in (v,w))
            changed += a!=b
    return dict(edges=total,measured=measured,legacy_different=changed)


def one(i):
    d,families,folder,root,guide,depth,sha = STATE
    group = families[i]
    ids = {x:d.ids[x] for x in group}
    genes = np.asarray(sorted(ids.values()),np.int64)
    tree,check = local.parse(folder,i,ids)
    if check["species_tree_sha256"]!=sha or check["family_id"]!=f"Family{i:07d}":
        raise ValueError("Unverified guide")
    path = folder/"gene_trees"/f"Family{i:07d}.rooted.nwk"
    meta = support(tree,path)
    raw = (folder/"gene_trees"/f"Family{i:07d}.raw.nwk").read_text()
    x,y = np.triu_indices(len(genes),1)
    left,right = genes[x],genes[y]
    keys = left*d.n+right
    valid = (root[left]==root[right])&(d.sp[left]!=d.sp[right])
    keys = keys[valid]
    flags = np.zeros((len(TESTS),len(keys)),np.uint8)
    for j,(tag,(cut,price)) in enumerate(TESTS.items()):
        pieces,stats = local.solve.reconcile(tree,ids,d.sp,guide,depth,cut,price)
        pair,bits = project(*local.flatten(pieces,genes,d.n),root)
        if not contains(keys,pair).all() or np.any(np.diff(pair)<=0):
            raise ValueError("Unknown or repeated pair")
        flags[j,np.searchsorted(keys,pair)] = bits
        if tag=="unchanged" and np.any(bits<3):
            raise ValueError("Ambiguous control")
        meta.update({tag+"_"+k:v for k,v in stats.items()})
    return hashlib.sha256(raw.encode()).digest(),keys,flags,meta


def confirm(d):
    run = REC/"production/R139-qfo-phy"
    stored, = (r for r in rows(HERE/"R222_ledger.tsv") if r["experiment"]=="R139")
    base = run/"out"/PHY
    work = run/"out"/WORKING
    composition = work/"phylogeny_candidate_superfamilies.txt"
    cp = work/"high_sensitivity_checkpoint"
    if (digest(run/"verified.json")!=stored["execution"] or digest(composition)!=stored["candidate"]
           or digest(base/"species_tree.rooted.nwk")!=stored["tree"]
           or list(d.ids)!=(cp/"gene_names.txt").read_text().splitlines()
           or not np.array_equal(np.load(cp/"gene_to_species.npy"),d.sp)):
        raise ValueError("Unmatched frozen run")
    families = pp._read_clusters(composition)
    eligible = sorted(int(f.stem.split(".")[0][6:]) for f in (base/"gene_trees").glob("Family*.raw.nwk"))
    if len(eligible)!=int(stored["gene_trees"]) or len(eligible)!=len(set(eligible)):
        raise ValueError("Unexpected coverage")
    root = labels(read_groups(d.out/"orthohmm_orthogroups.txt",d.ids,named=True),d.n)
    _,graph = local.model.inputs("qfo")
    guide = graph["lca"]
    depth = [0]*len(guide)
    for v,kids in reversed(local.model.postorder(guide,int(d.sp.max())+1)):
        for c in kids:
            depth[c] = depth[v]+1
    return eligible,(d,families,base,root,guide,depth,stored["tree"])


def run(dest):
    global STATE
    validate()
    dest.mkdir()
    clock,stats = {},Counter()
    with timed(clock,"check"):
        d = Input("qfo")
        active,STATE = confirm(d)
        prior = read(REC/"results/R105b-qfo/audit.json")
        ref = cache(d,"R122","events")
        result = dict(keys=ref["keys"],**{k:np.zeros(len(ref["keys"]),np.uint8) for k in TESTS})
        seen = np.zeros(len(ref["keys"]),bool)
    with timed(clock,"resolve"):
        evidence = hashlib.sha256()
        with ProcessPoolExecutor(max_workers=task_cpus(),mp_context=multiprocessing.get_context("fork")) as pool:
            for i,(sha,keys,bits,meta) in enumerate(pool.map(one,active,chunksize=32),1):
                evidence.update(sha)
                idx = np.searchsorted(ref["keys"],keys)
                if not np.array_equal(ref["keys"][idx],keys) or seen[idx].any():
                    raise ValueError("Unmatched family")
                seen[idx] = True
                stats.update(meta)
                for k,v in zip(TESTS,bits,strict=True):
                    result[k][idx] = v
                if i%3000==0:
                    print("replayed",i,flush=True)
    with timed(clock,"audit"):
        if not seen.all() or evidence.hexdigest()!=prior["input_trees"]:
            raise ValueError("Incomplete R122 roster")
        check_alternative(result,ref,STATE[3])
        summary = []
        previous = result["unchanged"]>0
        for tag in TESTS:
            chosen = result[tag]
            record = {k[len(tag)+1:]:v for k,v in stats.items() if k.startswith(tag+"_")}
            summary.append(dict(variant=tag,trees=len(active),pairs=len(previous),prior=int(previous.sum()),
                   edges=stats["edges"],measured=stats["measured"],legacy_different=stats["legacy_different"],
                   proposed=int(((chosen>0)&~previous).sum()),certain=int(((chosen>=3)&~previous).sum()),
                   strict=int(((chosen==7)&~previous).sum()),excluded=int(((chosen==0)&previous).sum()),**record))
        table(dest/"events.tsv",summary)
        np.savez_compressed(dest/"resolutions.npz",**result)
    write(dest/"verified.json",dict(dataset=d.name,job=os.environ["SLURM_JOB_ID"],clock=clock,control=evidence.hexdigest(),
          code=digest(__file__),solver=digest(local.solve.__file__),
          files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1])
