"""R040. Combine disjoint recoveries with optional conservative copy resolution."""
import argparse
import os
import resource
import time

import numpy as np

from common import REC,digest,read,timed,write
from core_repair import islands,Rule,rules as intact
from parallel_copies import apply_paired,policies as parallel
from reference import Dataset
from report import table
from scope import composition
from scores import Outcome,group_stats,fragmentation
from screen_balanced import load as hierarchy
from screen_coherent import seed_evidence,policies,identical
from screen_graft import plus
from screen_islands import controls
from screen_sparse import tests as bridges
from screen_support import coalesce


def cache(d,key,name):
    root=REC/f"results/{key}-{d.name}"
    f=root/(name+".npz")
    if digest(f)!=read(root/"verified.json")["files"][f.name]:
        raise ValueError("Artifact changed")
    return dict(np.load(f))


def split_labels(seq,new):
    low=np.full(int(seq.max())+1,new.max()+1,np.int64)
    high=np.full_like(low,-1)
    np.minimum.at(low,seq,new)
    np.maximum.at(high,seq,new)
    return (low!=high)[seq]


def partition(assembled,changed,split,target):
    """Only split groups untouched by a proposed bridge; disjoint by construction."""
    separate=split&~changed
    g=assembled.copy()
    g[separate]=target[separate]+int(g.max())+1
    return g


def install(baseline,components):
    # Unmodified groups map to themselves. Isolated groups can never be
    # incorporated into a bridge, so we can overlay after joining.
    novel=baseline.copy()
    for g in components:
        novel[list(g)]=baseline[g[0]]
    active=np.zeros(len(baseline),bool)
    for g in components:
        active[list(g)]=True
    if np.any(np.bincount(baseline)[baseline[active]]!=1):
        raise AssertionError("Non-isolated input")
    return novel,active


def interventions(d,pre,seq,can,phy,lengths):
    x,y,w,ratio=seed_evidence(d)
    choices={p.name:(p,0.) for p in intact()}
    choices.update({p.name:(p,k) for p,k in policies()})
    designs={
        "seq":["mutual","inparalog"],
        "phy":["30copy-0-clique","d100g05c15l75","d75g25c15l75","d75g15c15l75","clique"]}
    tests={p.name:p for p in bridges()}
    support={"seq":["either_strong","margin_similar","either_many","margin_selected"],
             "phy":["either_strong","margin_matched","either_many","margin_strong","mutual_strong"]}
    _,tree=hierarchy(d.name)
    anchors=cache(d,"R022","support")
    splits={"none":(np.zeros(d.n,bool),seq)}
    for p in parallel():
        if p.name in {"45_unique_peel","45_certain_contained","28_unique_peel","28_certain_contained"}:
            g=apply_paired(seq,tree,anchors,p)
            splits[p.name]=split_labels(seq,g),g
    for name,g,free in (("seq",seq,seq),("phy",phy,can)):
        size,taxa,_,masks=composition(g,d.sp)
        masks_used={}
        for label in designs[name]:
            p,ratio_min=choices[label]
            groups=identical((pre,free),d.sp,x,y,w,ratio,p,ratio_min)
            masks_used[label]=install(g,groups)
        for amount in (1,3):
            data=cache(d,"R026",name+str(amount))
            for policy in support[name]:
                new,changed,added,delta=coalesce(g,masks,size,taxa,data,lengths,tests[policy])
                for island_label,(mapping,include) in masks_used.items():
                    if np.any(include&changed):
                        raise ValueError("Unexpected overlapping changes")
                    joint=np.where(include,mapping,new)
                    all_changed=include|changed
                    for split in (splits if name=="seq" else ("none",)):
                        sn,target=splits[split]
                        groups=partition(joint,all_changed,sn,target)
                        label=f"{amount}:{policy}:{island_label}:{split}"
                        yield name,label,groups,all_changed


def run(d,dest,clock):
    with timed(clock,"base"):
        pre,seq,can,phy,before=controls(d)
        lengths=np.load(REC/f"results/R003-{d.name}/trace.npz")["lengths"]
        p=np.load(REC/f"results/R002-{d.name}/pairs.npy",mmap_mode="r")
        n0=len(p)
        closure=group_stats(phy,d.sp)["cross_pairs"]
    rows=[]
    with timed(clock,"screen"):
        start,cpu=time.monotonic(),time.process_time()
        for mode,label,groups,mask in interventions(d,pre,seq,can,phy,lengths):
            elapsed,c=time.monotonic()-start,time.process_time()-cpu
            stats=group_stats(groups,d.sp)
            pairs=stats["cross_pairs"] if mode=="seq" else stats["cross_pairs"]-closure+n0
            results=[]
            for ref,base in zip(d.refs,before[mode]):
                after=(plus(ref,base,phy,groups,mask) if ref.qfo and mode=="phy"
                       else Outcome(ref,groups=groups))
                diff=after.change(base)
                results.append((diff["added_tp"],diff["lost_tp"],diff["added_fp"],diff["removed_fp"]))
                rows.append(dict(experiment=label,mode=mode,endpoint=ref.name,**after.summary,**diff,
                     **stats,native=pairs,**fragmentation(ref,groups),incremental_wall_s=elapsed,
                     incremental_cpu_s=c,process_hwm_kib=resource.getrusage(0).ru_maxrss))
            print(mode,label,results,flush=True)
            start,cpu=time.monotonic(),time.process_time()
        table(dest/"scores.tsv",rows)
    write(dest/"verified.json",dict(job=os.environ["SLURM_JOB_ID"],dataset=d.name,clock=clock,
             script=digest(__file__),files={f.name:digest(f) for f in dest.iterdir()}))


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("dataset")
    parser.add_argument("run")
    args=parser.parse_args()
    dest=REC/f"results/{args.run}"
    dest.mkdir(parents=True)
    clock={}
    with timed(clock,"load"):
        d=Dataset(args.dataset)
    run(d,dest,clock)
