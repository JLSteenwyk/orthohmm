"""R033: counterfactual rooting with actual stored gene trees. Never modify archives."""
import argparse
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
import hashlib
import multiprocessing as mp
import os

import numpy as np

from common import REC,PHY,WORKING,read,write,digest,verify,timed,equivalent,task_cpus
from orthohmm import phylogeny_pipeline as pp
from orthohmm.phylogeny import parse_species_tree,reconcile_gene_tree
from reference import Dataset
from report import table
from scores import Outcome,group_stats
from stages import checked

OPTIONS=("control","midpoint","min_variance","species_midpoint")


def trial(name,raw,genes,species,tree,alt,constraints,root):
    backbone=alt if root=="species_midpoint" else tree
    lookup={g:species[g] for g in genes}
    opts=(dict(unrooted_rooting=root) if root in ("midpoint","min_variance") else
          dict(species_tree=backbone,gene_species=lookup))
    gt=pp._root_external_gene_tree(raw,pp._gene_tokens(genes),**opts)
    result=reconcile_gene_tree(gt,backbone,lookup,family_id=name,
                 root_duplication_rule="species_overlap",pair_orthology_rule="positive_paralogy")
    if not constraints:
        return result
    out=pp.FamilyOutcome(family_id=name,genes=genes,root_groups=result.root_groups,
          ortholog_pairs=result.ortholog_pairs,ortholog_pair_confidence=result.ortholog_pair_confidence,
          reconciliation=result,checkpoint_hit=True,remapped_checkpoint_hit=False)
    return pp.apply_satellite_membership_constraints([out],constraints)[0][0]


def worker(index):
    d,tree,alt,species,clusters,merge=STATE
    name=f"Family{index:07d}"
    genes=clusters[index]
    raw=(d.out/PHY/"gene_trees"/(name+".raw.nwk")).read_text()
    items=[]
    for root in OPTIONS:
        result=trial(name,raw,genes,species,tree,alt,merge.get(index,()),root)
        label={g:min(d.ids[u] for u in members) for members in result.root_groups for g in members}
        encoded=[]
        for x,y,c in result.ortholog_pair_confidence:
            if label[x]==label[y]:
                i,j=sorted((d.ids[x],d.ids[y]))
                encoded.append(2*(i*d.n+j)+int(c=="high"))
        items.append((np.array([label[g] for g in genes],np.int32),np.array(encoded,np.int64)))
    return np.array([d.ids[g] for g in genes],np.int32),items,hashlib.sha256(raw.encode()).digest()


def run(d,dest,clock,limit):
    global STATE
    with timed(clock,"read"):
        path=d.out/PHY
        files=sorted(p.name for p in (d.root/"input").iterdir())
        species_root=path/"species_tree.rooted.nwk"
        tree=parse_species_tree(species_root,files).tree
        alt=parse_species_tree(species_root,files).tree
        alt.reroot_at_midpoint(update_bipartitions=False)
        alt.is_rooted=True
        (dest/"species_midpoint.nwk").write_text(alt.as_string(schema="newick"))
        _,species=pp._load_sequence_data(str(d.root/"input"),files)
        del _
        p=d.out/WORKING
        candidates=p/"phylogeny_candidate_superfamilies.txt"
        clusters=pp._read_clusters(candidates)
        index={g:i for i,genes in enumerate(clusters) for g in genes}
        merge=defaultdict(list)
        trace=p/"phylogeny_candidate_merges.json"
        for rec in read(trace):
            i=index[rec["source_genes"][0]]
            if not all(index[g]==i for key in ("source_genes","target_genes") for g in rec[key]):
                raise ValueError("Cross-family constraint")
            merge[i].append(rec)
        tasks=[i for i,c in enumerate(clusters) if pp.family_requires_reconciliation(c,species)]
        if limit:
            tasks=tasks[:limit]
        del index
        STATE=d,tree,alt,species,clusters,merge
        phy=d.groups("phy")
        canonical=checked(REC/f"results/R002-{d.name}","pairs.npy","pair_keys_sha")
        base=[Outcome(r,pairs=canonical) if r.qfo else Outcome(r,groups=phy) for r in d.refs]
        ncpu=task_cpus()
        print(len(tasks),"gene trees; CPUs",ncpu,flush=True)
    with timed(clock,"infer"):
        covered=np.zeros(d.n,bool)
        groups=[phy+d.n for _ in OPTIONS]
        pairs=[[] for _ in OPTIONS]
        h=hashlib.sha256()
        with ProcessPoolExecutor(max_workers=ncpu,mp_context=mp.get_context("fork")) as pool:
            for i,(genes,outputs,sha) in enumerate(pool.map(worker,tasks,chunksize=16)):
                h.update(sha)
                covered[genes]=True
                for j,(g,keys) in enumerate(outputs):
                    groups[j][genes]=g
                    pairs[j].append(keys)
                if i%1000==0:
                    print(i,len(tasks),flush=True)
    with timed(clock,"assess"):
        fixed=canonical[~covered[canonical//d.n]]
        rows=[]
        for root,g,pred in zip(OPTIONS,groups,pairs):
            full=np.sort(np.concatenate(pred+[fixed*2+1]))
            keys=full//2
            if np.any(np.diff(keys)<=0):
                raise AssertionError("Duplicate key")
            if root=="control":
                if not np.array_equal(canonical,keys):
                    raise ValueError("Pair mismatch "+str(len(np.setxor1d(canonical,keys))))
                if not equivalent(phy,g):
                    raise ValueError("Partition mismatch")
            stats=group_stats(g,d.sp)
            for ref,b in zip(d.refs,base):
                after=Outcome(ref,pairs=keys) if ref.qfo else Outcome(ref,groups=g)
                delta=after.change(b)
                rows.append(dict(experiment=root,mode="phy",endpoint=ref.name,**after.summary,**delta,
                    **stats,native=len(keys),trees=len(tasks)))
                print(root,ref.name,after.score,flush=True)
            np.savez(dest/(root+".npz"),keys=keys,high=full%2==1,groups=g)
        table(dest/"scores.tsv",rows)
    write(dest/"verified.json",dict(dataset=d.name,job=os.environ["SLURM_JOB_ID"],limit=limit,clock=clock,
           code=digest(__file__),tree=digest(species_root),gene_trees=h.hexdigest(),trace=digest(trace),
           candidates=digest(candidates),files={f.name:digest(f) for f in dest.iterdir()}))


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("dataset")
    p.add_argument("run")
    p.add_argument("--limit",type=int,default=0)
    args=p.parse_args()
    dest=REC/f"results/{args.run}"
    dest.mkdir(parents=True)
    clock={}
    verify()
    with timed(clock,"load"):
        d=Dataset(args.dataset)
    run(d,dest,clock,args.limit)
