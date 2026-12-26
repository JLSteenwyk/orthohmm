"""R218b. Disconnected components permit concurrent, independently reproducible MCL."""
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
import argparse
import os
import shutil
import subprocess

import numpy as np
import flow_parts as flow
from common import REC,digest,read,task_cpus,timed,write
from reference import Dataset
from report import table
from screen_combine import cache


def assign(pre,graph,bins):
    """Keep all genes of any one original parent in one shard."""
    x,y,w=graph
    n=len(pre)
    if not np.array_equal(pre[x],pre[y]):
        raise ValueError("Parents are not disconnected")
    degree=np.bincount(x,minlength=n)+np.bincount(y,minlength=n)
    work=np.bincount(pre,weights=degree.astype(float)**2)
    load=np.zeros(bins)
    where=np.full(len(work),-1,np.int32)
    for k in np.argsort(-work,kind="stable"):
        if not work[k]:
            break
        i=int(load.argmin())
        where[k]=i
        load[i]+=work[k]
    batch=where[pre[x]]
    order=np.argsort(batch,kind="stable")
    _,start=np.unique(batch[order],return_index=True)
    return [order[i:j] for i,j in zip(start,np.r_[start[1:],len(order)])]


def partition(binary,graph,pre,active,folder,workers,bins,inflation):
    folder.mkdir()
    batches=assign(pre,graph,bins)

    def one(i):
        sub=tuple(e[batches[i]] for e in graph)
        f,nodes=flow.encode(sub,folder,str(i))
        out=folder/f"{i}.out"
        with (folder/f"{i}.log").open("x") as log:
            subprocess.run([binary,str(f),"--abc","-te","1","-I",str(inflation),"-o",str(out)],
                           check=True,stdout=log,stderr=subprocess.STDOUT)
        labels=flow.read_part(out,pre,active,nodes)
        return nodes,labels[nodes]

    assigned=np.zeros(len(pre),bool)
    result=np.arange(len(pre),dtype=np.int32)
    with ThreadPoolExecutor(max_workers=workers) as pool:
        for j,future in enumerate(as_completed([pool.submit(one,i) for i in range(len(batches))])):
            nodes,labels=future.result()
            if assigned[nodes].any():
                raise ValueError("Overlapping shards")
            result[nodes]=labels
            assigned[nodes]=True
            print(folder.name,j+1,len(batches),len(nodes),flush=True)
    if not np.array_equal(np.flatnonzero(assigned),np.unique(np.r_[graph[0],graph[1]])):
        raise ValueError("Missing genes")
    return result


def run(name,dest,inflations):
    dest.mkdir()
    binary=Path(shutil.which(os.environ.get("MCL_BIN","mcl")))
    version=subprocess.check_output([binary,"--version"],text=True).splitlines()[0]
    if version!="mcl 22-282":
        raise ValueError("Use MCL 22-282")
    workers=task_cpus()
    clock={}
    with timed(clock,"input"):
        original=REC/f"results/R001-{name}"
        checks=read(original/"replay.json")["files"]
        if digest(original/"pre_refine.npy")!=checks["pre_refine.npy"]:
            raise ValueError("Changed input")
        pre=np.load(original/"pre_refine.npy")
        d=Dataset(name)
        can=d.groups("candidate")
        active=(np.bincount(can)[can]==1)&(np.bincount(pre)[pre]>1)
        old=cache(d,"R135","phy")
    parts={}
    graphs={}
    for code in ("H","G"):
        with timed(clock,"graph_"+code):
            graph=(flow.leaders(pre,active,cache(d,"R201","prior")) if code=="H" else
                   flow.network(pre,active,original,checks))
            graphs[code]=len(graph[0])
        for t in inflations:
            k=f"{code}{t:g}"
            with timed(clock,k):
                parts[k]=partition(binary,graph,pre,active,dest/k,workers,workers*3,t)
                np.save(dest/(k+".npy"),parts[k])
            if t==2:
                with timed(clock,k+"_repeat"):
                    again=partition(binary,graph,pre,active,dest/(k+"_repeat"),workers,workers*2+1,t)
                    if not np.array_equal(parts[k],again):
                        raise ValueError("Shard count affected result")
    for t in inflations:
        parts[f"C{t:g}"]=flow.intersection(parts[f"G{t:g}"],parts[f"H{t:g}"])
    np.savez_compressed(dest/"parts.npz",shattered=active,**parts)
    with timed(clock,"capacity"):
        table(dest/"upper.tsv",list(flow.upper(d,old["groups"],old["keys"],parts,active)))
    check=REC/f"results/R218-{name}/verified.json"
    compared=[]
    if check.exists():
        previous=cache(d,"R218","parts")
        for k,v in parts.items():
            if not np.array_equal(v,previous[k]):
                raise ValueError("Sharded MCL changed the partition")
            compared.append(k)
    write(dest/"verified.json",dict(dataset=name,clock=clock,job=os.environ["SLURM_JOB_ID"],cores=workers,
          code=digest(__file__),flow=digest(flow.__file__),mcl=version,binary=digest(binary),graphs=graphs,
          compared=compared,files={p.name:digest(p) for p in dest.iterdir() if p.is_file()}))


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("dataset")
    p.add_argument("run")
    p.add_argument("--inflation",type=float,nargs="+",choices=flow.INFLATION,default=[2.])
    args=p.parse_args()
    run(args.dataset,REC/"results"/args.run,args.inflation)
