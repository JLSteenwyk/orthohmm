"""R281. Test nested clade expansions with a new joint tree."""
import argparse
import os
from pathlib import Path
import shutil

import numpy as np
import flow_trees as driver
from panel import rows
from common import ARCHIVE,PHY,REC,read,write,digest,timed,task_cpus
from screen_combine import cache

ARMS = ("A",)


def qualified():
    gains = {"A":[],"G":[]}
    for dataset in ("ob","three","qfo"):
        base = REC/f"results/R281a-{dataset}"
        if digest(base/"limits.tsv")!=read(base/"verified.json")["files"]["limits.tsv"]:
            raise ValueError("Changed gains")
        for r in rows(base/"limits.tsv"):
            gains[r["experiment"]].append(float(r["max_gain"]))
    if any(len(v)!=5 for v in gains.values()) or tuple(k for k,v in gains.items() if sum(v)>=.010)!=ARMS:
        raise ValueError("Unexpected decision")


def selected(g,z):
    plan = {}
    order = np.argsort(g,kind="stable")
    starts = np.r_[0,np.cumsum(np.bincount(g))]
    for code in ARMS:
        a,b = np.divmod(z[code],len(g))
        if len(np.unique(np.r_[a,b]))!=2*len(a):
            raise ValueError("Multiple use")
        for x,y in zip(a,b):
            part = np.sort(np.r_[order[starts[x]:starts[x+1]],order[starts[y]:starts[y+1]]])
            if len(part)<3 or len(part)>300 or len(np.unique(g[part]))!=2:
                raise ValueError("Invalid joint candidate")
            plan.setdefault(tuple(part.tolist()),[]).append(code)
    return sorted(plan.items())


def run(name,dest,resume):
    driver.validate()
    if (dest/"verified.json").exists():
        raise ValueError("Already completed")
    clock={}
    dest.mkdir(exist_ok=resume)
    with timed(clock,"input"):
        d=driver.Input(name)
        qualified()
        z=cache(d,"R281a","edges")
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
              sources=[digest(REC/f"results/{stage}-{name}/verified.json") for stage in ("R135","R281a")],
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
