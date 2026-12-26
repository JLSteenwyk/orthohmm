"""R219. Deduplicate exact member sets across three candidate partitions, never across samples."""
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor,as_completed
import argparse
import os
from pathlib import Path
import shutil
import time

import numpy as np
import orthohmm.orthohmm
import leidenalg._c_leiden
from orthohmm import phylogeny_pipeline as pipeline

from common import ARCHIVE,PHY,REC,read,write,digest,timed,task_cpus
from flow_parts import capped
from panel import rows
from report import table
from screen_combine import cache
from reference import by_group
from stress_cli import validate
from teacher_data import Input

MODES=("G2","H2","C2")


def permitted(parent):
    """Upper bounds are applied before using any downstream predictions."""
    delta=defaultdict(list)
    for name in ("ob","three","qfo"):
        source=REC/f"results/{parent}-{name}"
        file=source/"upper.tsv"
        if digest(file)!=read(source/"verified.json")["files"][file.name]:
            raise ValueError("Wrong screen")
        for row in rows(file):
            if row["domain"]=="unassigned" and int(row["cap"])==300:
                delta[row["experiment"]].append(float(row["max_gain"]))
    if any(len(delta[key])!=5 for key in MODES):
        raise ValueError("Incomplete screen")
    return {k:sum(delta[k])/5 for k in MODES}


def roster(parts,g,sp):
    eligible=parts["shattered"]&(np.bincount(g)[g]==1)
    pool=defaultdict(list)
    for k in MODES:
        labels=parts[k]
        active,_=capped(labels,eligible,sp,300)
        for item in by_group(labels,np.flatnonzero(active)).values():
            pool[tuple(sorted(item))].append(k)
    return sorted(pool.items())


def encode(ids,genes,sp,output):
    n=len(ids)
    owners={}
    for clan in output.root_groups:
        owner=min(ids[x] for x in clan)
        owners.update({ids[g]:owner for g in clan})
    if sorted(owners)!=list(genes) or sum(map(len,output.root_groups))!=len(genes):
        raise ValueError("Lost genes or overlapping root families")
    pairs=[]
    for a,b,confidence in output.ortholog_pair_confidence:
        x,y=sorted((ids[a],ids[b]))
        if sp[x]==sp[y]:
            raise ValueError("Same-species claim")
        if owners[x]==owners[y]:
            pairs.append(2*(x*n+y)+int(confidence=="high"))
    return np.array([owners[g] for g in genes],np.int32),np.asarray(pairs,np.int64)


def infer(d,records,folder,config,tree,sequences,species,threads,modes=MODES):
    for child in ("candidate_fastas","alignments","gene_trees","checkpoints"):
        (folder/child).mkdir(exist_ok=True)
    sha=digest(tree.path)
    names=list(d.ids)
    order=sorted(range(len(records)),key=lambda i:
                 -len(records[i][0])*sum(len(sequences[names[x]]) for x in records[i][0]))

    def one(i):
        genes,arms=records[i]
        family=f"Family{i:07d}"
        labels=tuple(sorted(names[g] for g in genes))
        start=time.monotonic()
        reconcile=pipeline.family_requires_reconciliation(labels,species)
        if reconcile:
            out=pipeline._reconcile_family(family,labels,sequences,species,tree.tree,sha,config,
                                           folder,{},recovery_constraints=())
        else:
            out=pipeline._bypass_family(family,labels,species)
        owners,encoded=encode(d.ids,genes,d.sp,out)
        times=dict(index=i,arms=",".join(arms),genes=len(genes),taxa=len(set(d.sp[list(genes)])),
               roots=len(np.unique(owners)),calls=len(encoded),high=int((encoded%2).sum()),
               tree=int(reconcile),wall_s=time.monotonic()-start,cache=int(out.checkpoint_hit))
        return times,owners,encoded

    roots={k:np.arange(d.n,dtype=np.int32) for k in modes}
    block={k:np.full(d.n,-1,np.int32) for k in modes}
    calls={k:[] for k in modes}
    summary=[]
    with ThreadPoolExecutor(max_workers=threads) as pool:
        futures=[pool.submit(one,i) for i in order]
        for task in as_completed(futures):
            record,owners,encoded=task.result()
            summary.append(record)
            idx=record["index"]
            genes,arms=records[idx]
            for k in arms:
                use=list(genes)
                if (block[k][use]>=0).any():
                    raise ValueError("Overlapping blocks")
                block[k][use]=idx
                roots[k][use]=owners
                calls[k].append(encoded)
            if len(summary)%250==0:
                print("complete",len(summary),len(order),flush=True)
    summary.sort(key=lambda r:r["index"])
    table(folder/"families.tsv",summary)
    inference=np.asarray([bool(v["tree"]) for v in summary])
    totals=[]
    for k in modes:
        z=np.sort(np.concatenate(calls[k]+[np.empty(0,np.int64)]))
        keys=z//2
        x,y=np.divmod(keys,d.n)
        if (np.any(roots[k][x]!=roots[k][y]) or np.any(block[k][x]!=block[k][y])
                or (block[k][x]<0).any() or np.any(np.diff(keys)<=0)):
            raise ValueError("Pair identity")
        tree_call=inference[block[k][x]]
        np.savez_compressed(folder/(k+".npz"),keys=keys,high=(z%2==1),tree=tree_call,
                            family=block[k],roots=roots[k])
        items=[summary[i] for i,(_,arms) in enumerate(records) if k in arms]
        totals.append(dict(experiment=k,genes=int((block[k]>=0).sum()),blocks=len(items),
                trees=sum(r["tree"] for r in items),root_groups=sum(r["roots"] for r in items),
                native_calls=len(keys),tree_calls=int(tree_call.sum()),cache=sum(r["cache"] for r in items),
                shared_blocks=sum("," in r["arms"] for r in items),
                family_sum_s=sum(r["wall_s"] for r in items)))
    table(folder/"counts.tsv",totals)
    return len(summary),int(inference.sum())


def run(dataset,dest,parent,resume):
    validate()
    opportunities=permitted(parent)
    if max(opportunities.values())<.002:
        raise ValueError("Stop: no arm can reach the required effect")
    if (dest/"verified.json").exists():
        raise ValueError("Already verified")
    dest.mkdir(exist_ok=resume)
    threads=task_cpus()
    clock={}
    with timed(clock,"input"):
        d=Input(dataset)
        parts=cache(d,parent,"parts")
        original=cache(d,"R135","phy")["groups"]
        records=roster(parts,original,d.sp)
        if not records:
            raise ValueError("No blocks")
        src=read(REC/f"results/{parent}-{dataset}/verified.json")
        inputs=d.root/"input"
        files=sorted(p.name for p in inputs.iterdir())
        sequences,species=pipeline._load_sequence_data(str(inputs),files)
        tree=pipeline.parse_species_tree(d.out/PHY/"species_tree.rooted.nwk",files)
        aligner=ARCHIVE.parent.parent/"SOFTWARE/famsa_v2.5.2/famsa"
        builder=Path(shutil.which("FastTree"))
        config=pipeline.PhylogenyConfig(mode="reconcile",species_tree=str(tree.path),aligner=str(aligner),
               tree_builder=str(builder),root_duplication_rule="species_overlap",
               pair_orthology_rule="positive_paralogy",species_tree_rooting="min_variance")
        inputs=dict(dataset=dataset,arms=MODES,source=parent,blocks=src["files"]["parts.npz"],
                 choice=digest(__file__),tree=digest(tree.path),aligner=digest(aligner),builder=digest(builder),
                 method=digest(pipeline.__file__),bound=opportunities,records=records)
        if resume:
            import json
            if read(dest/"inputs.json")!=json.loads(json.dumps(inputs)):
                raise ValueError("Changed tree record")
        else:
            write(dest/"inputs.json",inputs)
        print("unique",len(records),"trees or single-copy blocks",flush=True)
    with timed(clock,"inference"):
        count,trees=infer(d,records,dest,config,tree,sequences,species,threads)
    validate()
    write(dest/"verified.json",dict(dataset=dataset,job=os.environ["SLURM_JOB_ID"],clock=clock,
          source=digest(__file__),blocks=count,trees=trees,threads=threads,
          files={p.name:digest(p) for p in dest.iterdir() if p.is_file()}))


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("dataset")
    p.add_argument("run")
    p.add_argument("--parent",default="R218b")
    p.add_argument("--resume",action="store_true")
    args=p.parse_args()
    run(args.dataset,REC/"results"/args.run,args.parent,args.resume)
