"""R223. Add intact recovered sources as context for local partner placement."""
from collections import defaultdict
import os
from pathlib import Path
import shutil
import sys

import numpy as np
import flow_trees as driver
from common import ARCHIVE,PHY,REC,digest,read,task_cpus,timed,write
from flow_parts import sources,capped
from reference import by_group
from screen_combine import cache


def roster(parts,g,sp):
    assigned=np.bincount(g)[g]>1
    pool=defaultdict(list)
    for k in driver.MODES:
        part=parts[k]
        intact=sources(g,parts["shattered"],part)["intact"]
        active,_=capped(part,intact,sp,300)
        if not np.array_equal(np.bincount(g[active])[g[active]],np.bincount(g)[g[active]]):
            raise ValueError("Incomplete recipient")
        for genes in by_group(part,np.flatnonzero(active)).values():
            if assigned[genes].any() and np.unique(g[genes]).size>=2:
                pool[tuple(sorted(genes))].append(k)
    return sorted(pool.items())


def run(dataset,dest):
    driver.validate()
    dest.mkdir()
    clock={}
    with timed(clock,"inputs"):
        d=driver.Input(dataset)
        parts=cache(d,"R218b","parts")
        g=cache(d,"R135","phy")["groups"]
        records=roster(parts,g,d.sp)
        existing=REC/f"results/R219-{dataset}"
        prior=existing/"inputs.json"
        if digest(prior)!=read(existing/"verified.json")["files"][prior.name]:
            raise ValueError("Changed R219 input")
        inputs=read(prior)
        if (inputs["blocks"]!=digest(REC/f"results/R218b-{dataset}/parts.npz") or
                inputs["choice"]!=digest(driver.__file__) or inputs["method"]!=digest(driver.pipeline.__file__)):
            raise ValueError("Not the R219 workflow")
        if set(k for k,_ in records)&{tuple(k) for k,_ in inputs["records"]}:
            raise ValueError("Reused R219 candidate")
        files=sorted(p.name for p in (d.root/"input").iterdir())
        sequences,species=driver.pipeline._load_sequence_data(str(d.root/"input"),files)
        tree=driver.pipeline.parse_species_tree(d.out/PHY/"species_tree.rooted.nwk",files)
        aligner=ARCHIVE.parent.parent/"SOFTWARE/famsa_v2.5.2/famsa"
        builder=Path(shutil.which("FastTree"))
        if (digest(aligner)!=inputs["aligner"] or digest(builder)!=inputs["builder"]
                or digest(tree.path)!=inputs["tree"]):
            raise ValueError("Changed toolchain")
        config=driver.pipeline.PhylogenyConfig(mode="reconcile",species_tree=str(tree.path),
                aligner=str(aligner),tree_builder=str(builder),root_duplication_rule="species_overlap",
                pair_orthology_rule="positive_paralogy",species_tree_rooting="min_variance")
        write(dest/"inputs.json",dict(reference=digest(prior),records=records))
        print("unique",len(records),sum(len(g) for g,_ in records),"assignments",flush=True)
    with timed(clock,"inference"):
        count,trees=driver.infer(d,records,dest,config,tree,sequences,species,task_cpus())
    driver.validate()
    write(dest/"verified.json",dict(dataset=dataset,clock=clock,job=os.environ["SLURM_JOB_ID"],
          blocks=count,trees=trees,source=digest(__file__),driver=digest(driver.__file__),
          files={f.name:digest(f) for f in dest.iterdir() if f.is_file()}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
