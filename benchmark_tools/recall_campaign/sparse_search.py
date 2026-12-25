"""R025: bounded HMM re-search from representative genes only into absent taxa."""
import argparse
import ctypes as ct
import os
import time
from pathlib import Path

import numpy as np

from common import HERE, REC, digest, read, task_cpus, timed, verify, write
from rescue_search import en, SpeciesSequences, stack, evaluate
from reference import Dataset
from scope import composition
from check_rescue import find, unique_order
from stages import checked


def bind(path):
    c=ct.CDLL(str(path)).best_seed
    i,p=ct.c_int32,ct.c_void_p
    c.argtypes=(i,p,p,p,i,p,p,p,i,i,p)
    c.restype=i
    return c


def rank(fn,q,db,idx,cap,cpu):
    n,m=len(q.ids),len(db.ids)
    if (idx.k!=5 or idx.alpha_size!=20 or len(idx.kmer_offsets)!=3200001 or
            idx.kmer_offsets[-1]!=len(idx.kmer_entries)):
        raise ValueError("Requires full positional 5-mers")
    args=(q.flat_sequences,q.offsets,q.lengths,db.lengths,idx.kmer_offsets,idx.kmer_entries)
    dtypes=(np.uint8,np.int64,np.int32,np.int32,np.int64,np.int64)
    if any(a.dtype!=t or not a.flags.c_contiguous for a,t in zip(args,dtypes)):
        raise ValueError("Wrong layout")
    out=np.full((n,1,4),-1,np.int32)
    ptr=[a.ctypes.data for a in args]
    if fn(n,*ptr[:3],m,*ptr[3:],cap,cpu,out.ctypes.data):
        raise RuntimeError("Seed selection failed")
    return out


def representatives(groups,sp,lengths,number):
    size,taxa,_,masks=composition(groups,sp)
    active=np.flatnonzero((size[groups]>1)&(taxa[groups]<sp.max()+1))
    bylen=active[np.lexsort((active,lengths[active],groups[active]))]
    labels,start,count=np.unique(groups[bylen],return_index=True,return_counts=True)
    median=lengths[bylen[start+(count//2)]].astype(float)
    offsets=np.abs(lengths[bylen]-np.repeat(median,count))
    order=bylen[np.lexsort((bylen,offsets,groups[bylen]))]
    priority=np.arange(len(order))-np.repeat(start,count)
    chosen=priority<number
    genes=order[chosen]
    return genes.astype(np.int32),priority[chosen].astype(np.int32),masks[groups[genes]]


def remainder(groups,pre,sp,lengths,number):
    """Complete the R025 search at unchanged parameters, excluding shattered families."""
    size,taxa,_,masks=composition(groups,sp)
    single=(size[groups]==1)&(np.bincount(pre)[pre]==1)
    multi=(size[groups]>1)&(taxa[groups]<sp.max()+1)
    earlier,_,_=representatives(groups,sp,lengths,number)
    multi[earlier]=False
    genes=np.flatnonzero(single|multi).astype(np.int32)
    return genes,number+multi[genes].astype(np.int32),masks[groups[genes]]


def search(d,dest,number,cap,lib,clock,*,extend=False):
    fn=bind(lib)
    cpus=task_cpus()
    with timed(clock,"representatives"):
        groups=np.load(REC/f"results/R001-{d.name}/seq.npy")
        trace=checked(REC/f"results/R003-{d.name}","trace.npz","trace")
        lengths=trace["lengths"]
        if extend:
            pre=np.load(REC/f"results/R001-{d.name}/pre_refine.npy")
            genes,priority,masks=remainder(groups,pre,d.sp,lengths,number)
        else:
            genes,priority,masks=representatives(groups,d.sp,lengths,number)
        inputs=sorted((d.root/"input").iterdir())
        selected=np.full(d.n,-1,np.int32)
        selected[genes]=np.arange(len(genes),dtype=np.int32)
        files=[]
        sequence=[None]*len(genes)
        for path in inputs:
            db=SpeciesSequences.from_fasta(path,path.name)
            ids=np.array([d.ids[g] for g in db.ids],np.int32)
            files.append((path,int(d.sp[ids[0]]),ids))
            if len(np.unique(d.sp[ids]))!=1 or not np.array_equal(lengths[ids],db.lengths):
                raise ValueError("Mismatched proteome")
            for i in np.flatnonzero(selected[ids]>=0):
                sequence[selected[ids[i]]]=db.get_sequence(i).copy()
        lens=lengths[genes]
        flat=np.concatenate(sequence)
        offsets=np.cumsum(lens,dtype=np.int64)-lens
        del sequence
        print(len(genes),"potential queries")
    output={k:[] for k in ("x","y","score","representative","support")}
    times=[]
    with timed(clock,"search"):
        for f,taxon,ids in files:
            a=time.monotonic()
            take=np.flatnonzero((masks[:,taxon//64]&(np.uint64(1)<<np.uint64(taxon%64)))==0)
            query=SpeciesSequences("queries",range(len(take)),flat,offsets[take],lens[take])
            target=SpeciesSequences.from_fasta(f,f.name)
            idx=en.prepare_kmer_index(target,k=5,use_reduced_alphabet=False)
            b=time.monotonic()
            seeds=rank(fn,query,target,idx,cap,cpus)
            c=time.monotonic()
            del idx
            # The native HMM accepts physically contiguous query batches.
            # Compact selected rows in increasing physical order before scoring.
            use=np.flatnonzero(seeds[:,0,0]>=0)
            if len(use):
                parts=[flat[offsets[i]:offsets[i]+lens[i]] for i in take[use]]
                ln=lens[take[use]]
                compact=SpeciesSequences("compact",range(len(use)),np.concatenate(parts),
                        np.cumsum(ln,dtype=np.int64)-ln,ln)
                qi,t,k,s,n=evaluate(compact,target,seeds[use],cpus)
                x,y=genes[take[use[qi]]],ids[t]
                score=s/np.sqrt(lengths[x].astype(float)*lengths[y])
                for key,value in zip(output,(x,y,score,priority[take[use[qi]]],seeds[use[qi],0,1:])):
                    output[key].append(value)
                hits=len(x)
            else:
                hits=0
            e=time.monotonic()
            rec=dict(taxon=taxon,queries=len(take),candidates=len(use),hits=hits,
                     index=b-a,rank=c-b,hmm=e-c)
            print(rec,flush=True)
            times.append(rec)
    with timed(clock,"verify"):
        result={k:np.concatenate(rows) for k,rows in output.items()}
        kk=result["x"].astype(np.int64)*d.n+result["y"]
        keys,order=unique_order(kk)
        found=np.zeros(len(kk),bool)
        q,t,w=[np.load(d.checkpoint/f"hit_{key}.npy",mmap_mode="r") for key in ("queries","targets","scores")]
        for i in range(0,len(q),2000000):
            ix=slice(i,i+2000000)
            known,prev=find(keys,order,q[ix].astype(np.int64)*d.n+t[ix])
            if not np.array_equal(w[ix][known],result["score"][prev]):
                raise ValueError("Nonidentical HMM scores")
            found[prev]=True
        novel={k:v[~found] for k,v in result.items()}
        novel["rank"]=np.ones(len(novel["x"]),np.uint8)
        np.savez(dest/"novel.npz",**novel)
        print("total",len(kk),"novel",len(novel["x"]))
    write(dest/"verified.json",dict(job=os.environ["SLURM_JOB_ID"],dataset=d.name,clock=clock,
            lib=digest(lib),code=digest(__file__),kernel=digest(HERE/"sparse_seed.c"),cpus=cpus,
            representatives=number,extend=extend,cap=cap,stats=times,files={"novel.npz":digest(dest/"novel.npz")}))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("dataset")
    p.add_argument("run")
    p.add_argument("--number",type=int,default=3)
    p.add_argument("--cap",type=int,default=64)
    p.add_argument("--extend",action="store_true")
    p.add_argument("--lib",type=Path,default=REC/"sp1.so")
    args=p.parse_args()
    dest=REC/f"results/{args.run}"
    dest.mkdir(parents=True)
    verify()
    clock={}
    with timed(clock,"dataset"):
        d=Dataset(args.dataset)
    search(d,dest,args.number,args.cap,args.lib,clock,extend=args.extend)
