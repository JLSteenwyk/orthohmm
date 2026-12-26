"""R242. Competitive profile-based candidate expansions, followed by fresh reconciliation."""
import argparse
import os
from pathlib import Path
import shutil

import numpy as np
import flow_trees as driver
from profile_window import choices
from common import ARCHIVE,PHY,REC,read,write,digest,timed,task_cpus
from screen_combine import cache

SCOPES=("overlap","disjoint")
CHANNELS=("raw","excess","seq")
ARMS=tuple(f"{t}_{s}" for t in SCOPES for s in CHANNELS)


def selected(g,z):
    offset=np.r_[0,np.cumsum(np.bincount(g))]
    indices=np.argsort(g,kind="stable")
    pool={}
    for domain in SCOPES:
        by_policy=dict(choices(z,domain))
        for channel in CHANNELS:
            active=by_policy[channel+"_reciprocal"]
            x,y=z["x"][active],z["y"][active]
            if np.unique(np.r_[x,y]).size!=2*len(x):
                raise ValueError("Competing proposals")
            for a,b in zip(x,y):
                left=indices[offset[a]:offset[a+1]]
                right=indices[offset[b]:offset[b+1]]
                if min(len(left),len(right))<2 or len(left)+len(right)>300:
                    raise ValueError("Ineligible root pair")
                key=tuple(np.sort(np.r_[left,right]).tolist())
                pool.setdefault(key,[]).append(f"{domain}_{channel}")
    return sorted(pool.items())


def run(name,dest,resume):
    driver.validate()
    if (dest/"verified.json").exists():
        raise ValueError("Already completed")
    clock={}
    dest.mkdir(exist_ok=resume)
    with timed(clock,"input"):
        d=driver.Input(name)
        z=cache(d,"R230","features")
        g=cache(d,"R135","phy")["groups"]
        plan=selected(g,z)
        files=sorted(p.name for p in (d.root/"input").iterdir())
        sequences,species=driver.pipeline._load_sequence_data(str(d.root/"input"),files)
        tree=driver.pipeline.parse_species_tree(d.out/PHY/"species_tree.rooted.nwk",files)
        aligner=ARCHIVE.parent.parent/"SOFTWARE/famsa_v2.5.2/famsa"
        builder=Path(shutil.which("FastTree"))
        config=driver.pipeline.PhylogenyConfig(mode="reconcile",species_tree=str(tree.path),
              aligner=str(aligner),tree_builder=str(builder),root_duplication_rule="species_overlap",
              pair_orthology_rule="positive_paralogy",species_tree_rooting="min_variance")
        values=dict(records=[[list(genes),arms] for genes,arms in plan],tree=digest(tree.path),
              sources=[digest(REC/f"results/{stage}-{name}/verified.json") for stage in ("R135","R230")],
              code=digest(__file__),driver=digest(driver.__file__),method=digest(driver.pipeline.__file__),
              aligner=digest(aligner),builder=digest(builder))
        if resume:
            if values!=read(dest/"inputs.json"):
                raise ValueError("Not the same tree experiment")
        else:
            write(dest/"inputs.json",values)
        print("merged blocks",len(plan),sum(len(genes) for genes,_ in plan),"placements")
    with timed(clock,"inference"):
        blocks,trees=driver.infer(d,plan,dest,config,tree,sequences,species,task_cpus(),ARMS)
    driver.validate()
    write(dest/"verified.json",dict(dataset=name,clock=clock,job=os.environ["SLURM_JOB_ID"],
          source=digest(__file__),threads=task_cpus(),blocks=blocks,trees=trees,
          files={p.name:digest(p) for p in dest.iterdir() if p.is_file()}))


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("dataset")
    p.add_argument("target")
    p.add_argument("--resume",action="store_true")
    args=p.parse_args()
    run(args.dataset,REC/"results"/args.target,args.resume)
