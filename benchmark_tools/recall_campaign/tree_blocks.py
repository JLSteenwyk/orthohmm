"""R515b. Repeat the same raw-tree cross in bounded, independently checked workers."""
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor, as_completed
import gc
import os
from pathlib import Path
import subprocess
import sys
import time

import numpy as np

import tree_cross as c
from common import REC, digest, read, write, task_cpus, timed
from panel import rows
from report import table


def indices(shard,n):
    if shard<0 or shard>=16 or n<16:
        raise ValueError("Invalid part")
    return np.array([shard]) if shard<8 else np.arange(shard,n,8)


def run_part(ds,guide_name,folder,shard):
    c.source.validate()
    folder.mkdir()
    folder_in,names,sp,labels,incoming,of,oh,data,trees,prior=c.evidence(ds)
    guide={"of":of,"oh":oh}[guide_name]
    idx={g:i for i,g in enumerate(names)}
    size,rich,groups=data["size"],data["richness"],data["family"]
    needs,missing=c.source.classify(size,rich,data["numbers"])
    if missing.any():
        raise ValueError("Incomplete inventory")
    order=np.argsort(groups,kind="stable")
    start=np.r_[0,size.cumsum()]
    records=[]
    ids=[]
    assigned=[]
    reference=[]
    guarded=[]
    for step,i in enumerate(indices(shard,len(size))):
        members=order[start[i]:start[i+1]]
        begin=time.process_time()
        if step%500==0 or len(members)>1000:
            gc.collect()
            print("begin",shard,step,i,len(members),flush=True)
        if not needs[i] and rich[i]==1:
            part=np.full(len(members),members[0],np.int32)
            keys=votes=np.empty(0,np.int64)
            choice="single_taxon"
        else:
            owners={names[j]:labels[sp[j]] for j in members}
            token={incoming[j]:names[j] for j in members}
            raw=c.raw_tree(folder_in,trees[i]) if needs[i] else None
            group,keys,votes,choice=c.family(raw,token,owners,guide,idx,len(names))
            if group.keys()!=set(members):
                raise ValueError("Incomplete membership")
            part=np.fromiter((group[g] for g in members),np.int32)
        ids.append(members)
        assigned.append(part)
        reference.append(keys)
        guarded.append(votes)
        records.append(dict(source=i,choice=choice,n=len(members),richness=rich[i],
               roots=len(np.unique(part)),reference=len(keys),guarded=len(votes),
               equal=np.array_equal(keys,votes),cpu_s=time.process_time()-begin))
    table(folder/"trees.tsv",records)
    np.savez_compressed(folder/"part.npz",ids=np.concatenate(ids),groups=np.concatenate(assigned),
                        reference=np.concatenate(reference),guarded=np.concatenate(guarded))
    c.source.validate()
    write(folder/"verified.json",dict(dataset=ds,guide=guide_name,shard=shard,source=prior,
          job=os.environ["SLURM_JOB_ID"],code=digest(__file__),method=digest(c.__file__),
          files={p.name:digest(p) for p in folder.iterdir()}))
    print("completed",shard,len(records),flush=True)


def check_keys(keys,groups,sp):
    n=len(groups)
    keys=np.sort(keys)
    a,b=np.divmod(keys,n)
    if (np.any(np.diff(keys)<=0) or np.any(a<0) or np.any(a>=b)
          or np.any(b>=n) or np.any(sp[a]==sp[b]) or np.any(groups[a]!=groups[b])):
        raise ValueError("Invalid or duplicated pair")
    return keys


def assemble(ds,guide,parts,dest):
    _,names,sp,_,_,_,_,data,_,prior=c.evidence(ds)
    size,rich,groups=data["size"],data["richness"],data["family"]
    needs,missing=c.source.classify(size,rich,data["numbers"])
    if missing.any() or sorted(parts)!=list(range(16)):
        raise ValueError("Invalid shard set")
    g=np.full(len(names),-1,np.int32)
    calls={"reference":[],"guarded":[]}
    stats=defaultdict(lambda:defaultdict(int))
    manifest=[]
    tagged=[]
    for shard,base in sorted(parts.items()):
        receipt=read(base/"verified.json")
        if (receipt["dataset"]!=ds or receipt["guide"]!=guide or receipt["shard"]!=shard
            or receipt["source"]!=prior or receipt["code"]!=digest(__file__)
            or receipt["method"]!=digest(c.__file__)
            or set(receipt["files"])!={"part.npz","trees.tsv"}
            or any(digest(base/k)!=v for k,v in receipt["files"].items())):
            raise ValueError("Different part")
        wanted=indices(shard,len(size))
        items=list(rows(base/"trees.tsv"))
        if [int(x["source"]) for x in items]!=wanted.tolist():
            raise ValueError("Incorrect shard roster")
        for i,record in zip(wanted,items):
            state=record["choice"]
            if (int(record["n"])!=size[i] or int(record["richness"])!=rich[i] or
                    (state.startswith("single_")==bool(needs[i]))):
                raise ValueError("Different input family")
            totals=stats[state]
            totals["families"]+=1
            totals["n"]+=int(size[i])
            if state!="single_taxon":
                totals["reference"]+=int(record["reference"])
                totals["guarded"]+=int(record["guarded"])
                totals["changed"]+=int(record["equal"]=="False")
            if needs[i]:
                tagged.append(record)
        with np.load(base/"part.npz") as f:
            ids=f["ids"]
            if (len(ids)!=size[wanted].sum() or len(np.unique(ids))!=len(ids)
                or np.any(g[ids]!=-1) or not np.array_equal(groups[ids],np.repeat(wanted,size[wanted]))):
                raise ValueError("Incorrect protein roster")
            g[ids]=f["groups"]
            for name in calls:
                arr=f[name]
                if (sum(int(v[name]) for v in items)!=len(arr) or
                    not np.array_equal(groups[arr//len(g)],np.repeat(wanted,[int(v[name]) for v in items]))):
                    raise ValueError("Incorrect call counts")
                calls[name].append(arr)
        manifest.append(dict(shard=shard,part=base.name,job=receipt["job"],sha=digest(base/"verified.json")))
    canonical=np.full(len(g),len(g),np.int32)
    np.minimum.at(canonical,g,np.arange(len(g)))
    if (np.any(g<0) or np.any(g!=canonical[g]) or np.any(groups[g]!=groups) or len(tagged)!=needs.sum()):
        raise ValueError("Family crossing or invalid partition")
    out=dict(groups=g)
    for name,parts_ in calls.items():
        out[name]=check_keys(np.concatenate(parts_),groups,sp)
    if ds=="ob" and guide=="of":
        old=REC/"results/R515-ob"
        proof=read(old/"verified.json")
        if (proof["code"]!=digest(c.__file__) or proof["source"]!=prior or
            proof["files"]["predictions.npz"]!=digest(old/"predictions.npz")):
            raise ValueError("Invalid control")
        with np.load(old/"predictions.npz") as f:
            if any(not np.array_equal(out[k],f[k]) for k in out):
                raise ValueError("Different from single process")
    np.savez_compressed(dest/"predictions.npz",**out)
    table(dest/"trees.tsv",sorted(tagged,key=lambda r:int(r["source"])))
    table(dest/"roots.tsv",[dict(guide=guide,choice=k,**stats[k]) for k in sorted(stats)])
    table(dest/"manifest.tsv",manifest)
    return prior


def run(ds,dest,guide):
    c.source.validate()
    if (dest/"verified.json").exists():
        raise ValueError("Already complete")
    dest.mkdir(exist_ok=True)
    clock={}
    workers=task_cpus()
    def launch(k):
        ready=[p for p in dest.glob(f"part-{k:02d}-*") if (p/"verified.json").exists()]
        if len(ready)>1:
            raise ValueError("More than one receipt")
        if ready:
            return ready[0]
        target=dest/f'part-{k:02d}-{os.environ["SLURM_JOB_ID"]}'
        subprocess.run([sys.executable,"-X","faulthandler","-u",__file__,ds,dest.name,guide,
                        str(k),target.name],check=True)
        return target
    with timed(clock,"independent"):
        parts={}
        with ThreadPoolExecutor(max_workers=workers) as pool:
            futures={pool.submit(launch,k):k for k in [7,0,1,2,3,4,5,6,*range(8,16)]}
            for job in as_completed(futures):
                parts[futures[job]]=job.result()
    with timed(clock,"audit"):
        prior=assemble(ds,guide,parts,dest)
    c.source.validate()
    write(dest/"verified.json",dict(dataset=ds,guide=guide,job=os.environ["SLURM_JOB_ID"],clock=clock,
         source=prior,code=digest(__file__),method=digest(c.__file__),workers=workers,
         files={p.name:digest(p) for p in dest.iterdir() if p.is_file()}))


if __name__=="__main__":
    ds,label,guide=sys.argv[1:4]
    out=REC/"results"/label
    if len(sys.argv)>4:
        run_part(ds,guide,out/sys.argv[5],int(sys.argv[4]))
    else:
        run(ds,out,guide)
