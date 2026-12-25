"""R052. Change only the secondary proposal alphabet and seed length."""
import argparse
import ctypes as ct
import os
from pathlib import Path
import time

import numpy as np
from orthohmm.search import secondary,prefilter
from check_secondary import prepare
from common import REC,HERE,digest,timed,write,task_cpus
from check_rescue import unique_order,find
from sparse_search import representatives,remainder


def scorer(lib,word,cap):
    fn=ct.CDLL(str(lib)).rank_words
    p,i=ct.c_void_p,ct.c_int32
    fn.argtypes=(i,p,p,p,i,p,p,p,i,i,i,i,p)
    fn.restype=i
    alpha=20 if word<=5 else 9
    def choose(q,t,threads):
        secondary._check_layout(q)
        secondary._check_layout(t)
        qflat=q.flat_sequences
        if alpha==9:
            qflat=prefilter._remap_flat(qflat,prefilter.REDUCED_ALPHA,len(qflat))
        idx=prefilter.prepare_kmer_index(t,k=word,use_reduced_alphabet=alpha==9)
        if (idx.alpha_size!=alpha or len(idx.kmer_offsets)!=1+alpha**word
            or idx.kmer_entries.dtype!=np.int64 or idx.kmer_offsets.dtype!=np.int64):
            raise ValueError("Incorrect seed index")
        out=np.full(q.num_sequences,-1,np.int32)
        ptr=[a.ctypes.data for a in (qflat,q.offsets,q.lengths,t.lengths,idx.kmer_offsets,idx.kmer_entries)]
        if fn(len(out),*ptr[:3],t.num_sequences,*ptr[3:],cap,threads,alpha,word,out.ctypes.data):
            raise RuntimeError("Failed seed pilot")
        return out
    return choose


def run(d,dest,clock,args):
    cpus=task_cpus()
    with timed(clock,"prepare"):
        chk,db,sp,targets=prepare(d)
        g=np.load(REC/f"results/R001-{d}/seq.npy")
        pre=np.load(REC/f"results/R001-{d}/pre_refine.npy")
        if args.extend:
            genes,rank,masks=remainder(g,pre,sp,db.lengths,3)
        else:
            genes,rank,masks=representatives(g,sp,db.lengths,3)
        choose=scorer(args.lib,args.word,args.cap)
    stats=[]
    result=[]
    ticks=[]
    with timed(clock,"search"):
        def timed_choose(q,t,threads):
            w=time.monotonic()
            candidates=choose(q,t,threads)
            ticks.append(time.monotonic()-w)
            return candidates
        original=secondary.coherent_targets
        try:
            secondary.coherent_targets=timed_choose
            for target,ids in targets:
                start=time.monotonic()
                taxon=int(sp[ids[0]])
                mask=(masks[:,taxon//64]&(np.uint64(1)<<np.uint64(taxon%64)))==0
                active=genes[mask]
                q=secondary.SpeciesSequences("pilot",range(len(active)),db.flat_sequences,
                                         db.offsets[active],db.lengths[active])
                hits=secondary.search_missing(q,target,"BLOSUM62",cpus)
                sig=hits.evalues<1e-4
                rows=hits.query_indices[sig]
                result.append((active[rows],ids[hits.target_indices[sig]],hits.scores[sig],rank[mask][rows]))
                stats.append(dict(taxon=taxon,queries=len(active),n=hits.candidate_count,hits=len(rows),
                                  seed=ticks[-1],wall=time.monotonic()-start))
                print(stats[-1],flush=True)
        finally:
            secondary.coherent_targets=original
    with timed(clock,"compare"):
        x,y,s,ranks=[np.concatenate(v) for v in zip(*result)]
        keys,order=unique_order(x.astype(np.int64)*len(g)+y)
        previous=np.zeros(len(keys),bool)
        q,t,w=[np.load(chk/f"hit_{field}.npy",mmap_mode="r") for field in ("queries","targets","scores")]
        for i in range(0,len(q),2000000):
            a=slice(i,i+2000000)
            mask,index=find(keys,order,q[a].astype(np.int64)*len(g)+t[a])
            if not np.array_equal(w[a][mask],s[index]):
                raise ValueError("Scorer drift")
            previous[index]=True
        print("significant",len(s),"new",int((~previous).sum()))
        np.savez(dest/"novel.npz",x=x[~previous],y=y[~previous],score=s[~previous],
                 representative=ranks[~previous],rank=np.ones(int((~previous).sum()),np.uint8))
    write(dest/"verified.json",dict(dataset=d,job=os.environ["SLURM_JOB_ID"],clock=clock,stats=stats,
          cpus=cpus,word=args.word,cap=args.cap,extended=args.extend,code=digest(__file__),
          app=digest(secondary.__file__),source=digest(HERE/"maskpilot.c"),lib=digest(args.lib),
          files={"novel.npz":digest(dest/"novel.npz")}))


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("dataset")
    p.add_argument("run")
    p.add_argument("word",type=int,choices=[4,5,6,7])
    p.add_argument("--cap",type=int,default=64)
    p.add_argument("--lib",type=Path,default=REC/"mask1.so")
    p.add_argument("--extend",action="store_true")
    args=p.parse_args()
    dest=REC/f"results/{args.run}"
    dest.mkdir(parents=True)
    run(args.dataset,dest,{},args)
