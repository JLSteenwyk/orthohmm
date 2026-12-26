"""R082. Replicate the joint complement and rooting intervention on development seeds only."""
import argparse
import os
from types import SimpleNamespace

import numpy as np
import orthohmm.orthohmm
from orthohmm.search import secondary
from orthohmm.phylogeny_pipeline import select_species_tree_families,PhylogenyConfigurationError
import leidenalg._c_leiden

from common import REC,ARCHIVE,WORKING,PHY,labels,read_groups,digest,write,read,timed
from maskpilot import scorer
from reference import native_pairs
from report import table
from sim_replay import (case_inputs,sim,load_accuracy_checkpoint,closure,summary,
                        tree_variants,supplement)
from combine_seeds import distinct
from screen_sparse import new_edges
from joint import joins


def search(inputs,ids,sp,seq,hits,word,cap):
    original=secondary.coherent_targets
    try:
        secondary.coherent_targets=scorer(REC/"mask1.so",word,cap)
        lengths,extra=supplement(inputs,ids,sp,seq,hits)
    finally:
        secondary.coherent_targets=original
    return lengths,tuple(a[extra[3]<3] for a in extra[:3])


def support(groups,sp,names,lengths):
    blocks={}
    for i,g in enumerate(groups):
        blocks.setdefault(g,[]).append(names[i])
    fake=[(f"G{i:07d}",tuple(group)) for i,group in enumerate(blocks.values())]
    species=dict(zip(names,map(str,sp)))
    sequences={k:range(v) for k,v in zip(names,lengths)}
    try:
        chosen=select_species_tree_families(fake,species,sequences,sorted(set(species.values())))
        return len(chosen)
    except PhylogenyConfigurationError:
        return 0


def evaluate(row,base,dest,extended=False):
    name,truth,records,owners,species=case_inputs(row,"dev")
    folder=base/name
    root=folder/"seq"
    names,sp,x,y,s=load_accuracy_checkpoint(root/"out"/WORKING/"high_sensitivity_checkpoint")
    sp=np.asarray(sp)
    hits=tuple(np.asarray(a) for a in (x,y,s))
    ids={g:i for i,g in enumerate(names)}
    if set(ids)!=set(owners) or len(ids)!=len(names):
        raise ValueError("Changed ID space")
    for r in records:
        from pathlib import Path
        if digest(root/"input"/Path(r["absolute_path"]).name)!=r["sha256"]:
            raise ValueError("Changed FASTA")
    truth_keys=np.array(sorted(min(ids[a],ids[b])*len(ids)+max(ids[a],ids[b])
                             for a,b in truth["ortholog_pairs"]),np.int64)
    seq=labels(read_groups(root/"out/orthohmm_orthogroups.txt",ids,named=True),len(ids))
    phy=folder/"phy"
    can=labels(read_groups(phy/"out"/WORKING/"phylogeny_candidate_superfamilies.txt",ids),len(ids))
    if len(np.unique(sp))>=10 or np.bincount(seq).max()>=70:
        raise ValueError("Additional pre-split trace required")
    arms={"seq":(seq,seq,closure(seq,sp),closure(seq,sp))}
    if read(folder/"phy.json")["status"]=="complete":
        groups=labels(read_groups(phy/"out/orthohmm_orthogroups.txt",ids,named=True),len(ids))
        native=native_pairs(phy/"out"/PHY/"orthohmm_pairwise_orthologs.tsv",ids,sp)
        calls=tree_variants(phy,ids,sp,can,groups,native)
        arms["phy"]=groups,can,calls["original"],calls["midpoint_equal"]
    if extended:
        import extend_search as ext
        fn=ext.bind(REC/"extend1.so")
        def candidate(q,t,threads):
            qr=ext.prefilter._remap_flat(q.flat_sequences,ext.prefilter.REDUCED_ALPHA,len(q.flat_sequences))
            return ext.rank(fn,q,qr,t,threads)[:,0,0].copy()
        previous=secondary.coherent_targets
        try:
            secondary.coherent_targets=candidate
            lengths,extra=supplement(root/"input",ids,sp,seq,hits)
        finally:
            secondary.coherent_targets=previous
        channels={"R095":(tuple(a[extra[3]<3] for a in extra[:3]),)}
    else:
        lengths,k6=search(root/"input",ids,sp,seq,hits,6,32)
        _,k7=search(root/"input",ids,sp,seq,hits,7,64)
        old=np.load(REC/"results"/("R049-dev" if base.name=="R034b-dev" else "R049c-dev")/(name+".npz"))
        k5=tuple(old[k][old["rank"]<3] for k in ("x","y","score"))
        channels={"R069":(k6,),"R068":(k7,),"R077":(k5,k7),"R078":(k6,k7),"R060":(k5,)}
    rows=[]
    markers=[]
    for key,parts in channels.items():
        novel=distinct(len(ids),parts)
        h=tuple(np.r_[a,b] for a,b in zip(hits,novel))
        for m,(g,c,control,orig) in arms.items():
            edges=new_edges(SimpleNamespace(sp=sp),g,seq,c,h,m)
            check=read(folder/(m+".json"))
            measured=summary(control,truth_keys)
            if any(measured[k]!=check[k] for k in measured):
                raise ValueError("Different control score")
            previous=closure(g,sp)
            for rule,(new,mask) in joins(g,sp,edges,lengths,m):
                extra=np.setdiff1d(closure(new,sp),previous,assume_unique=True)
                result=summary(np.union1d(orig,extra),truth_keys)
                rows.append(dict(seed=row["seed"],condition=row["condition"],mode=m,
                    experiment=f"{key}:{rule}",**result,**{"d_"+k:result[k]-v for k,v in measured.items()}))
        if "phy" not in arms:
            baseline=support(can,sp,names,lengths)
            if baseline:
                raise ValueError("Marker failure did not replicate")
            edges=new_edges(SimpleNamespace(sp=sp),can,seq,can,h,"phy")
            for rule,(new,mask) in joins(can,sp,edges,lengths,"phy"):
                both=(new[truth_keys//len(ids)]==new[truth_keys%len(ids)])&(can[truth_keys//len(ids)]!=can[truth_keys%len(ids)])
                count=support(new,sp,names,lengths)
                markers.append(dict(seed=row["seed"],condition=row["condition"],channel=key,
                               method=rule,baseline=baseline,markers=count,added_true=int(both.sum())))
    return rows,markers


def run(dest,clock,extended=False):
    rows=[]
    markers=[]
    for label in ("R034c-dev","R034b-dev"):
        base=REC/"results"/label
        meta=read(base/"verified.json")
        rec=read(base/"inputs.json")
        if meta["stage"]!="dev" or digest(base/"scores.tsv")!=meta["files"]["scores.tsv"]:
            raise ValueError("Invalid dev baseline")
        for row in sim.cases(ARCHIVE)[rec["start"]:rec["end"]]:
            with timed(clock,f"{row['condition']}_{row['seed']}"):
                data,more=evaluate(row,base,dest,extended)
                rows.extend(data)
                markers.extend(more)
    table(dest/"scores.tsv",rows)
    table(dest/"markers.tsv",markers)
    write(dest/"verified.json",dict(stage="dev",source="R034,R049",job=os.environ["SLURM_JOB_ID"],
           code=digest(__file__),extended=extended,clock=clock,files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("run")
    p.add_argument("--extended",action="store_true")
    args=p.parse_args()
    dest=REC/f"results/{args.run}"
    dest.mkdir(parents=True)
    run(dest,{},args.extended)
