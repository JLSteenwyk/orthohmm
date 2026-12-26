"""R298. Extend tree inference only on globally qualifying large-block universes."""
import argparse
import os
from pathlib import Path
import shutil

import numpy as np

import tail_capacity as screen
from tail_capacity import driver
from common import ARCHIVE,REC,PHY,digest,read,task_cpus,timed,write
from report import table


def records(folder,modes):
    items = read(folder/"families.json")
    plan = [(tuple(genes),[t for t in tags if t in modes]) for genes,tags in items if set(tags)&set(modes)]
    if (not modes or len({g for g,_ in plan})!=len(plan)
            or any(not 300<len(g)<=1500 or list(g)!=sorted(set(g)) for g,_ in plan)):
        raise ValueError("Invalid plan")
    return plan


def empty(folder,modes,n):
    totals = []
    for k in modes:
        flags = np.zeros(0,bool)
        np.savez_compressed(folder/(k+".npz"),keys=np.empty(0,np.int64),high=flags,tree=flags,
                            family=np.full(n,-1,np.int32),roots=np.arange(n,dtype=np.int32))
        totals.append(dict(experiment=k,genes=0,blocks=0,trees=0,root_groups=0,native_calls=0,
                           tree_calls=0,cache=0,shared_blocks=0,family_sum_s=0.))
    table(folder/"counts.tsv",totals)
    return 0,0


def run(name,dest,resume):
    driver.validate()
    if (dest/"verified.json").exists():
        raise ValueError("Already complete")
    dest.mkdir(exist_ok=resume)
    clock = {}
    with timed(clock,"input"):
        modes = screen.eligible()
        root = REC/f"results/R297-{name}"
        plan = records(root,modes)
        d = driver.Input(name)
        files = sorted(p.name for p in (d.root/"input").iterdir())
        sequences,species = driver.pipeline._load_sequence_data(str(d.root/"input"),files)
        tree = driver.pipeline.parse_species_tree(d.out/PHY/"species_tree.rooted.nwk",files)
        aligner = ARCHIVE.parent.parent/"SOFTWARE/famsa_v2.5.2/famsa"
        builder = Path(shutil.which("FastTree"))
        prior = read(REC/f"results/R219-{name}/inputs.json")
        if (digest(aligner)!=prior["aligner"] or digest(builder)!=prior["builder"] or
                digest(tree.path)!=prior["tree"] or digest(driver.pipeline.__file__)!=prior["method"]):
            raise ValueError("Different toolchain")
        config = driver.pipeline.PhylogenyConfig(mode="reconcile",species_tree=str(tree.path),
            aligner=str(aligner),tree_builder=str(builder),root_duplication_rule="species_overlap",
            pair_orthology_rule="positive_paralogy",species_tree_rooting="min_variance")
        inputs = dict(records=[[list(t),v] for t,v in plan],modes=list(modes),code=digest(__file__),
                      screen=digest(root/"verified.json"),driver=digest(driver.__file__),
                      tree=prior["tree"],aligner=prior["aligner"],builder=prior["builder"],method=prior["method"])
        if resume:
            if read(dest/"inputs.json")!=inputs:
                raise ValueError("Different plan")
        else:
            write(dest/"inputs.json",inputs)
        print("new blocks",len(plan),sum(len(genes) for genes,_ in plan),"placements")
    with timed(clock,"trees"):
        if plan:
            count,trees = driver.infer(d,plan,dest,config,tree,sequences,species,task_cpus(),modes)
        else:
            count,trees = empty(dest,modes,d.n)
    driver.validate()
    write(dest/"verified.json",dict(dataset=name,job=os.environ["SLURM_JOB_ID"],source=digest(__file__),
          modes=modes,clock=clock,blocks=count,trees=trees,threads=task_cpus(),
          files={p.name:digest(p) for p in dest.iterdir() if p.is_file()}))


if __name__=="__main__":
    p = argparse.ArgumentParser()
    p.add_argument("dataset")
    p.add_argument("target")
    p.add_argument("--resume",action="store_true")
    args = p.parse_args()
    run(args.dataset,REC/"results"/args.target,args.resume)
