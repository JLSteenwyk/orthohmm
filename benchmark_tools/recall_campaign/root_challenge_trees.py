"""R528. Reconcile unique pairs of HMM-nominated intact roots, without truth labels."""
from concurrent.futures import ThreadPoolExecutor, as_completed
import os
from pathlib import Path
import shutil
import sys
import time

import numpy as np

from teacher_data import Input, validate
from orthohmm import phylogeny_pipeline as pp
from common import ARCHIVE, PHY, REC, digest, read, write, timed, task_cpus
from reference import contains
from report import table
from flow_trees import encode
import root_capacity as cap


def partition(g, p, lengths, bins=32):
    """Median of each size stratum for costing; disjoint complement for completion."""
    include={scope:mask for layer,scope,mask in cap.c.layers(p) if layer=="union"}
    sizes=np.bincount(g)
    total=np.bincount(g, weights=lengths).astype(np.int64)
    x,y=p["x"],p["y"]
    cost=(sizes[x]+sizes[y])*(total[x]+total[y])
    record={}
    for strict in (False,True):
        target=np.flatnonzero(include["challenge"]&(include["strict"]==strict))
        for j,section in enumerate(np.array_split(target[np.argsort(cost[target],kind="stable")],bins)):
            if not len(section):
                continue
            for k,i in enumerate(section):
                record[int(i)]=dict(strict=int(strict),bin=j,weight=len(section),
                    pilot=int(k==len(section)//2),size=int(sizes[x[i]]+sizes[y[i]]),work=int(cost[i]))
    return record


def check_prior(g,keys):
    a,b=np.divmod(keys,len(g))
    if (np.any(np.diff(keys)<=0) or np.any(a>=b) or np.any(g[a]!=g[b])):
        raise ValueError("Invalid within-root assignments")
    return np.bincount(g[a],minlength=g.max()+1)


def split_calls(g,prior,coded):
    pairs=np.sort(coded)
    keys=pairs//2
    a,b=np.divmod(keys,len(g))
    if np.any(a>=b) or np.any(np.diff(keys)<=0):
        raise ValueError("Duplicate native assignment")
    intra=g[a]==g[b]
    return int(contains(prior,keys[intra]).sum()), pairs[~intra]


def calls(ref,current):
    """Union; bits 0 and 1 indicate presence, 2 and 3 high confidence."""
    keys=np.union1d(ref//2,current//2)
    tags=np.zeros(len(keys),np.uint8)
    for index,src in enumerate((ref,current)):
        tags[np.searchsorted(keys,src//2)] |= (1+4*(src%2)).astype(np.uint8)<<index
    return keys,tags


def run(ds,dest,arm):
    validate()
    if arm not in ("pilot","rest"):
        raise ValueError("Unspecified stratum")
    clock={}
    dest.mkdir()
    threads=task_cpus()
    for child in ("candidate_fastas","alignments","gene_trees","checkpoints"):
        (dest/child).mkdir()
    with timed(clock,"input"):
        d=Input(ds)
        old,p,stamp=cap.sources(d)
        g,prior=old["groups"],old["keys"]
        count=check_prior(g,prior)
        offsets=np.r_[0,np.bincount(g).cumsum()]
        order=np.argsort(g,kind="stable")
        names=list(d.ids)
        inputs=d.root/"input"
        files=sorted(path.name for path in inputs.iterdir())
        sequences,species=pp._load_sequence_data(str(inputs),files)
        tree=pp.parse_species_tree(d.out/PHY/"species_tree.rooted.nwk",files)
        sha=digest(tree.path)
        aligner=ARCHIVE.parent.parent/"SOFTWARE/famsa_v2.5.2/famsa"
        builder=Path(shutil.which("FastTree"))
        config=pp.PhylogenyConfig(mode="reconcile",species_tree=str(tree.path),aligner=str(aligner),
                tree_builder=str(builder),root_duplication_rule="species_overlap",
                pair_orthology_rule="positive_paralogy",species_tree_rooting="min_variance")
        lengths=np.fromiter((len(sequences[g]) for g in names),np.int64)
        strata=partition(g,p,lengths)
        schedule=sorted((i for i,r in strata.items() if r["pilot"]==(arm=="pilot")),
                        key=lambda i:-strata[i]["work"])
        print("requests",len(schedule),"total",len(strata),flush=True)
        write(dest/"inputs.json",dict(source=stamp,code=digest(__file__),tree=sha,
               aligner=digest(aligner),builder=digest(builder),method=digest(pp.__file__),
               encode=digest(Path(__file__).with_name("flow_trees.py")),config=str(config),
               count=len(strata),scheduled=schedule))
    def one(i):
        x,y=int(p["x"][i]),int(p["y"][i])
        genes=tuple(sorted(np.r_[order[offsets[x]:offsets[x+1]],order[offsets[y]:offsets[y+1]]]))
        labels=tuple(sorted(names[j] for j in genes))
        family=f"Joint{i:07d}"
        if not pp.family_requires_reconciliation(labels,species):
            raise ValueError("No repeated species")
        start=time.monotonic()
        decision=pp._reconcile_family(family,labels,sequences,species,tree.tree,sha,config,
                                      dest,{},recovery_constraints=())
        raw=dest/"gene_trees"/(family+".raw.nwk")
        if decision.root_choice=="reference":
            ref=decision
        else:
            _,ref=pp._choose_reconciliation(raw.read_text(),family,labels,tree.tree,
                                  {a:species[a] for a in labels},config,True,False,None)
        if decision.checkpoint_hit:
            raise ValueError("Unexpected reuse")
        left,ref_pairs=encode(d.ids,genes,d.sp,ref)
        right,guard_pairs=encode(d.ids,genes,d.sp,decision)
        if (not np.array_equal(left,right) or set(g[list(genes)])!={x,y}):
            raise ValueError("Different guarded root groups")
        nr=len(np.unique(left))
        kept0,cross0=split_calls(g,prior,ref_pairs)
        kept1,cross1=split_calls(g,prior,guard_pairs)
        keys,bits=calls(cross0,cross1)
        elapsed=time.monotonic()-start
        rec=dict(index=i,x=x,y=y,**strata[i],roots=nr,choice=decision.root_choice,
                 prior=int(count[x]+count[y]),kept_reference=kept0,kept_guarded=kept1,
                 cross_reference=len(cross0),cross_guarded=len(cross1),
                 shared=int(((bits&3)==3).sum()),high=int((bits==15).sum()),
                 wall_s=elapsed,raw=digest(raw),alignment=digest(dest/"alignments"/(family+".faa")),
                 annotated=digest(dest/"gene_trees"/(family+".reconciled.nwk")),
                 checkpoint=digest(dest/"checkpoints"/(family+".json")))
        return i,rec,keys,bits
    results={}
    with timed(clock,"trees"):
        with ThreadPoolExecutor(max_workers=threads) as pool:
            jobs=[pool.submit(one,i) for i in schedule]
            for f in as_completed(jobs):
                i,r,k,b=f.result()
                results[i]=(r,k,b)
                if len(results)%100==0 or arm=="pilot" and len(results)%8==0:
                    print("families",len(results),len(schedule),flush=True)
    with timed(clock,"save"):
        if set(results)!=set(schedule):
            raise ValueError("Missing inference")
        rows,keys,tags=zip(*(results[i] for i in sorted(results)))
        offsets=np.r_[0,np.cumsum([len(k) for k in keys])]
        table(dest/"families.tsv",rows)
        np.savez_compressed(dest/"calls.npz",index=np.array(sorted(results)),
                            offsets=offsets,keys=np.concatenate(keys),tags=np.concatenate(tags))
        stats=[]
        for strict in (0,1):
            active=[r for r in rows if r["strict"]==strict]
            joined=[r for r in active if r["roots"]==1]
            clean=[r for r in joined if r["prior"]==r["kept_reference"]==r["kept_guarded"]]
            stats.append(dict(strict=strict,n=len(active),joined=len(joined),clean=len(clean),
                 cross=sum(r["cross_guarded"] for r in joined),shared=sum(r["shared"] for r in joined),
                 clean_shared=sum(r["shared"] for r in clean),family_s=sum(r["wall_s"] for r in active),
                 weighted_s=sum(r["wall_s"]*r["weight"] for r in active) if arm=="pilot" else "",
                 max_wall_s=max(r["wall_s"] for r in active)))
        table(dest/"counts.tsv",stats)
    validate()
    write(dest/"verified.json",dict(dataset=ds,job=os.environ["SLURM_JOB_ID"],clock=clock,
           source=stamp,arm=arm,code=digest(__file__),threads=threads,
           files={f.name:digest(f) for f in dest.iterdir() if f.is_file()}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2],sys.argv[3])
