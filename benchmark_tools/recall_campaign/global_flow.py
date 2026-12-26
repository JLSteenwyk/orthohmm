"""R524. Global Markov flow on two HMM-only RBNH graph layers."""
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

import numpy as np
import conditional_graph as source
from common import REC,WORKING,digest,frozen,read,write,timed,task_cpus
from flow_parts import encode,read_part
from scores import group_stats
from report import table

MCL="991813a1183ef3d4836e92cb439124c93dde06225dbe2a079120ccc756b7bad7"


def edges(ds,stage):
    base=REC/f"results/R523-{ds}"
    proof=read(base/"verified.json")
    if proof["dataset"]!=ds or proof["code"]!=digest(source.__file__):
        raise ValueError("Different calibration code")
    if stage=="native":
        file=REC/f"results/R001-{ds}/rbnh.npz"
        target=proof["control"]
    elif stage=="conditional":
        file=base/"network.npz"
        target=proof["files"][file.name]
    else:
        raise ValueError("Unknown stage")
    if digest(file)!=target:
        raise ValueError("Changed graph")
    return dict(np.load(file)),proof["inputs"],target


def verify_graph(z,n):
    x,y,w=z["x"],z["y"],z["weight"]
    if (not len(x) or len(x)!=len(y) or len(x)!=len(w) or x.min()<0 or y.max()>=n or
        np.any(x>=y) or np.any(np.diff(x.astype(np.int64)*n+y)<=0) or
        not np.isfinite(w).all() or np.any(w<=0)):
        raise ValueError("Invalid input edges")
    return x,y,w


def cluster(folder,graph,binary,cpus,n,clock):
    with TemporaryDirectory(dir=folder) as tmp:
        with timed(clock,"emit"):
            path,nodes=encode(graph,Path(tmp),"graph")
            stamp=digest(path)
        out=folder/"mcl.out"
        with timed(clock,"flow"),(folder/"process.log").open("x") as stream:
            subprocess.run(["/usr/bin/time","-v",binary,str(path),"--abc","-te",str(cpus),"-I","1.5",
                            "-o",str(out)],check=True,stdout=stream,stderr=subprocess.STDOUT)
    with timed(clock,"partition"):
        labels=read_part(out,np.zeros(n,np.int8),np.ones(n,bool),nodes)
        groups=np.unique(labels,return_inverse=True)[1].astype(np.int32)
    return groups,len(nodes),stamp


def run(ds,dest,stage):
    source.validate()
    dest.mkdir()
    binary=Path(os.environ["MCL_BIN"])
    if digest(binary)!=MCL:
        raise ValueError("MCL version")
    cpu=task_cpus()
    clock={}
    with timed(clock,"input"):
        z,inputs,control=edges(ds,stage)
        path=frozen(ds)/"out"/WORKING/"high_sensitivity_checkpoint"
        if digest(path/"manifest.json")!=inputs or digest(path/"gene_to_species.npy")!=read(
                path/"manifest.json")["files"]["gene_to_species.npy"]["sha256"]:
            raise ValueError("Changed owners")
        sp=np.load(path/"gene_to_species.npy")
        graph=verify_graph(z,len(sp))
    groups,n,stamp=cluster(dest,graph,binary,cpu,len(sp),clock)
    with timed(clock,"stats"):
        stats=dict(stage=stage,edges=len(z["x"]),genes=len(sp),active=n,
                   cores=cpu,**group_stats(groups,sp))
        table(dest/"flow.tsv",[stats])
        np.save(dest/"partition.npy",groups,allow_pickle=False)
    write(dest/"verified.json",dict(job=os.environ["SLURM_JOB_ID"],dataset=ds,clock=clock,
           code=digest(__file__),program=MCL,source=control,input_abc=stamp,stage=stage,
           files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2],sys.argv[3])
