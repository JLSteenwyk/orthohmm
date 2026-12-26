"""R112-113: measure precision of post-join competition guards on development inputs."""
import argparse
import os
import time
from pathlib import Path

import numpy as np
import orthohmm.orthohmm
import leidenalg._c_leiden
from orthohmm import family_recovery as rec, reciprocal_cores as cores
from orthohmm.search import missing_taxa as mt
from orthohmm.search.sequences import SequenceStore
from common import REC,HERE,ARCHIVE,WORKING,PHY,digest,timed,read,write,labels,read_groups,task_cpus
from copy_risk import alternatives
from dev_channels import sim,case_inputs,load_accuracy_checkpoint,tree_variants,summary,closure
from panel import rows
from report import table
from reference import Dataset,native_pairs
from candidate import root,extra_pairs
from screen_bridge import get_hits
from screen_combine import cache
from screen_sparse import read_extra
from screen_islands import controls
from screen_graft import plus
from scores import Outcome


def sim_cases():
    for label in ("R034c-dev","R034b-dev"):
        base=REC/"results"/label
        meta=read(base/"inputs.json")
        for row in sim.cases(ARCHIVE)[meta["start"]:meta["end"]]:
            yield "dev",base,row
    manifest=REC/"simulation/validation/verified.json"
    if digest(manifest)!="86c3da7e3a93b06e4706bf46083dd15f02f14f44412fb60e592a4174c34e41ea":
        raise ValueError("Validation receipt")
    for i,row in enumerate(read(manifest)["datasets"]):
        yield "validation",REC/f"results/R102p{i//7*7}-validation",row


def simulated(row,stage,base):
    name,truth,records,owners,species=case_inputs(row,stage)
    seq_folder=base/name/"seq"
    phy_folder=base/name/"phy"
    files=sorted(p.name for p in (seq_folder/"input").iterdir())
    if {Path(r["absolute_path"]).name:r["sha256"] for r in records} != {
            f:digest(seq_folder/"input"/f) for f in files}:
        raise ValueError("Changed input")
    names,sp,x,y,s=load_accuracy_checkpoint(seq_folder/"out"/WORKING/"high_sensitivity_checkpoint")
    sp=np.asarray(sp,np.int32)
    ids={g:i for i,g in enumerate(names)}
    if set(ids)!=set(owners):
        raise ValueError("Unknown gene")
    seq=labels(read_groups(seq_folder/"out/orthohmm_orthogroups.txt",ids,named=True),len(ids))
    if len(set(sp))>=10 or np.bincount(seq).max()>=70:
        raise ValueError("Need pre-refinement labels")
    store=SequenceStore.from_fasta_directory(seq_folder/"input",files)
    lengths=np.empty(len(ids),np.int32)
    for _,gene,ln in store.get_gene_lengths():
        lengths[ids[gene]]=ln
    genes,masks=rec.representatives(seq,sp,lengths)
    extra,_=mt.search(store,ids,sp,genes,masks,"BLOSUM62",1e-4,task_cpus())
    h=rec.evidence.leaders(sp,(x,y,s),extra)
    keys=np.array(sorted(min(ids[a],ids[b])*len(ids)+max(ids[a],ids[b])
                         for a,b in truth["ortholog_pairs"]),np.int64)
    arms={"seq":(seq,seq,closure(seq,sp),closure(seq,sp))}
    if read(base/name/"phy.json")["status"]=="complete":
        can=labels(read_groups(phy_folder/"out"/WORKING/"phylogeny_candidate_superfamilies.txt",ids),len(ids))
        g=labels(read_groups(phy_folder/"out/orthohmm_orthogroups.txt",ids,named=True),len(ids))
        native=native_pairs(phy_folder/"out"/PHY/"orthohmm_pairwise_orthologs.tsv",ids,sp)
        calls=tree_variants(phy_folder,ids,sp,can,g,native)
        arms["phy"]=g,can,native,calls["midpoint_equal"]
    return seq,arms,sp,lengths,h,keys


def trials(pre,g,can,sp,lengths,h,mode):
    plan=rec.RecoveryPlan.prepare(sp,pre,can,lengths,h,phylogenetic=mode=="phy")
    joined,active=plan.recover(g)
    for name,new in alternatives(g,joined,active,sp,h):
        yield name,cores.separate_cores(new,sp,h) if mode=="seq" else new


def simulations(clock):
    expected={}
    for p,source in (("R082b","dev"),("R108","validation")):
        table_path=REC/"results/R082b-dev/scores.tsv" if source=="dev" else HERE/(p+"_scores.tsv")
        for r in rows(table_path):
            if (source=="dev" and r["experiment"]!=("R069:margin_similar" if r["mode"]=="seq"
                                               else "R069:either_matched")):
                continue
            if r.get("status","complete")=="complete":
                expected[int(r["seed"]),r["condition"],r["mode"]]=tuple(int(r[k]) for k in ("tp","fp","fn"))
    result=[]
    for stage,folder,row in sim_cases():
        with timed(clock,str(row["seed"])+"_"+row["condition"]):
            pre,arms,sp,lengths,h,keys=simulated(row,stage,folder)
            for m,(g,can,control,orig) in arms.items():
                base=summary(control,keys)
                for label,new in trials(pre,g,can,sp,lengths,h,m):
                    if m=="seq":
                        pred=closure(new,sp)
                    else:
                        added=extra_pairs(len(sp),g,new,sp,np.arange(len(g)))
                        pred=np.sort(np.r_[orig,added])
                    obs=summary(pred,keys)
                    if label=="unrestricted":
                        k=row["seed"],row["condition"],m
                        wanted=expected.pop(k)
                        if tuple(obs[i] for i in ("tp","fp","fn"))!=wanted:
                            raise ValueError((k,wanted,obs))
                    result.append(dict(stage=stage,seed=row["seed"],condition=row["condition"],mode=m,
                        experiment=label,**obs,**{"d_"+k:obs[k]-v for k,v in base.items()}))
    if expected:
        raise ValueError("Missing simulations")
    return result


def real(dataset,clock):
    result=[]
    with timed(clock,"input"):
        d=Dataset(dataset)
        pre,seq,can,phy,before=controls(d)
        lengths=np.load(REC/f"results/R003-{d.name}/trace.npz")["lengths"]
        extra=read_extra(d,"R053")
        h=rec.evidence.leaders(d.sp,get_hits(d),tuple(extra[k] for k in ("x","y","score")))
        native=root(d,can,phy,"equal")
        prior=[Outcome(r,pairs=native) if r.qfo else b for r,b in zip(d.refs,before["phy"])]
    for m,g,origin in (("seq",seq,seq),("phy",phy,can)):
        with timed(clock,m):
            current=np.load(REC/f"results/R097-{d.name}/{m}.npy")
            t,c=time.monotonic(),time.process_time()
            for name,new in trials(pre,g,origin,d.sp,lengths,h,m):
                if name=="unrestricted" and not np.array_equal(new,current):
                    raise ValueError("No intervention control changed")
                larger=np.bincount(new)[new]>np.bincount(g)[g]
                for i,r in enumerate(d.refs):
                    after=plus(r,prior[i],g,new,larger) if m=="phy" and r.qfo else Outcome(r,groups=new)
                    result.append(dict(experiment=name,mode=m,endpoint=r.name,**after.summary,
                        **after.change(before[m][i]),affected=int((new!=current).sum()),
                        wall_s=time.monotonic()-t,cpu_s=time.process_time()-c))
                t,c=time.monotonic(),time.process_time()
    return result


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("dataset")
    p.add_argument("run")
    args=p.parse_args()
    dest=REC/f"results/{args.run}"
    dest.mkdir(parents=True)
    clock={}
    records=simulations(clock) if args.dataset=="dev" else real(args.dataset,clock)
    table(dest/"scores.tsv",records)
    import copy_risk
    write(dest/"verified.json",dict(dataset=args.dataset,clock=clock,job=os.environ["SLURM_JOB_ID"],
          code=digest(__file__),policy=digest(copy_risk.__file__),source="R083,R053,R034,R102",
          files={p.name:digest(p) for p in dest.iterdir()}))
