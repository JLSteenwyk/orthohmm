"""R237. Thread-count equivalence on a fixed subset of the new development library."""
import os
import sys
import numpy as np
from numba import set_num_threads

import profile_columns as align
from profile_nominate import nominate
from common import REC,HERE,read,write,digest,task_cpus
from report import table


def subset(folder):
    src=read(folder/"verified.json")
    for f in ("profiles.npz","emission.npy"):
        if src["files"][f]!=digest(folder/f):
            raise ValueError("Changed input")
    seen=dict(np.load(folder/"profiles.npz"))
    rng=np.random.default_rng(1099272)
    take=np.sort(rng.choice(len(seen["length"]),3072,replace=False))
    ind=np.concatenate([np.arange(seen["offset"][i],seen["offset"][i]+seen["length"][i]) for i in take])
    keep={k:seen[k] for k in ("background","transition")}
    keep.update({k:seen[k][take] for k in ("source","length","masks")})
    keep["seq"]=seen["seq"][ind]
    keep["offset"]=np.r_[0,np.cumsum(keep["length"])[:-1]]
    return keep,np.load(folder/"emission.npy",mmap_mode="r")[ind]


def run(dest):
    align.bank.validate()
    dest.mkdir()
    clock={}
    start=REC/"results/R233-ob"
    profile,emissions=subset(start)
    reports=[]
    t=task_cpus()
    if t<=1:
        raise ValueError("Need at least two workers")
    for workers in (t,1):
        use={}
        set_num_threads(workers)
        z,stats=nominate(profile,use)
        values=align.score(profile,emissions,z,workers,use)
        if workers>1:
            reference=z,values
            np.savez_compressed(dest/"check.npz",**z,scores=values)
        elif (not np.array_equal(values,reference[1]) or
              not all(np.array_equal(x,reference[0][k]) for k,x in z.items())):
            raise ValueError("Thread-sensitive output")
        clock[str(workers)]=use
        reports.append(dict(workers=workers,profiles=len(profile["source"]),pairs=len(values),
           disjoint=int((~z["overlap"]).sum()),rank_s=sum(v["wall_s"] for k,v in use.items() if
                         k.startswith(("index","rank"))),align_s=use["comparison"]["wall_s"]))
    table(dest/"timing.tsv",reports)
    write(dest/"verified.json",dict(dataset="ob",job=os.environ["SLURM_JOB_ID"],clock=clock,
           code=digest(__file__),bank=digest(start/"verified.json"),lib=digest(align.LIB),
           nominate=digest(HERE/"profile_nominate.py"),score=digest(align.__file__),
           files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1])
