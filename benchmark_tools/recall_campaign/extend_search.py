"""R088: re-rank a short list of collinear secondary candidates by ungapped extension."""
import argparse
import ctypes as ct
import os
import time

import numpy as np
import orthohmm.orthohmm
import leidenalg._c_leiden
from orthohmm.search import secondary,prefilter,engine as en
from check_secondary import prepare
from check_rescue import unique_order,find
from common import REC,HERE,digest,timed,task_cpus,write
from rescue_search import SpeciesSequences,evaluate
from sparse_search import representatives,remainder


def bind(library):
    fn=ct.CDLL(str(library)).ungapped
    p,i=ct.c_void_p,ct.c_int32
    fn.argtypes=(i,p,p,p,p,i,p,p,p,p,p,p,i,p)
    fn.restype=i
    return fn


def rank(fn,q,qr,t,threads):
    secondary._check_layout(q)
    secondary._check_layout(t)
    idx=prefilter.prepare_kmer_index(t,k=6,use_reduced_alphabet=True)
    m=np.ascontiguousarray(en.get_matrix("BLOSUM62"))
    args=(q.flat_sequences,qr,q.offsets,q.lengths,t.flat_sequences,t.offsets,t.lengths,
          idx.kmer_offsets,idx.kmer_entries,m)
    dtypes=(np.uint8,np.uint8,np.int64,np.int32,np.uint8,np.int64,np.int32,np.int64,np.int64,np.int8)
    if (any(a.dtype!=dt or not a.flags.c_contiguous for a,dt in zip(args,dtypes)) or
          m.shape!=(20,20) or q.flat_sequences.shape!=qr.shape or
          len(idx.kmer_offsets)!=531442 or idx.kmer_offsets[-1]!=len(idx.kmer_entries)):
        raise ValueError("Invalid input")
    ptr=[a.ctypes.data for a in args]
    result=np.full((q.num_sequences,3,4),-1,np.int32)
    if fn(q.num_sequences,*ptr[:4],t.num_sequences,*ptr[4:],threads,result.ctypes.data):
        raise MemoryError("Unable to rank seeds")
    return result


def run(d,dest,clock,tail):
    lib=REC/"extend1.so"
    fn=bind(lib)
    cpus=task_cpus()
    with timed(clock,"prepare"):
        chk,db,sp,targets=prepare(d)
        g=np.load(REC/f"results/R001-{d}/seq.npy")
        if tail:
            pre=np.load(REC/f"results/R001-{d}/pre_refine.npy")
            genes,ranks,masks=remainder(g,pre,sp,db.lengths,3)
        else:
            genes,ranks,masks=representatives(g,sp,db.lengths,3)
        qr=prefilter._remap_flat(db.flat_sequences,prefilter.REDUCED_ALPHA,len(db.flat_sequences))
    stats=[]
    parts=[]
    with timed(clock,"rank_and_score"):
        for t,ids in targets:
            start=time.monotonic()
            tax=int(sp[ids[0]])
            mask=(masks[:,tax//64]&(np.uint64(1)<<np.uint64(tax%64)))==0
            active=genes[mask]
            q=SpeciesSequences("anchor",range(len(active)),db.flat_sequences,db.offsets[active],db.lengths[active])
            data=rank(fn,q,qr,t,cpus)
            chosen=data[:,:,0]
            # Preserve the best nomination. Lower ranks below 18 are not pursued.
            chosen[:,1:][data[:,1:,2]<18]=-1
            keep=np.flatnonzero(chosen[:,0]>=0)
            candidates=int((chosen>=0).sum())
            used=int((data[:,:,2]>=35).sum())
            c=time.monotonic()
            ln=q.lengths[keep]
            compact=SpeciesSequences("compact",range(len(keep)),secondary._gather(q.flat_sequences,q.offsets[keep],ln),
                                       np.cumsum(ln,dtype=np.int64)-ln,ln)
            i,j,k,s,n=evaluate(compact,t,data[keep],cpus)
            if candidates!=n:
                raise ValueError("Count mismatch")
            ix=keep[i]
            full=s/np.sqrt(q.lengths[ix].astype(float)*t.lengths[j])
            z=data[ix,k]
            parts.append((active[ix],ids[j],full,ranks[mask][ix],k+1,z[:,1]+1,z[:,2],z[:,3]))
            row=dict(taxon=tax,queries=len(active),candidates=candidates,high=used,significant=len(i),
                   rank=c-start,wall=time.monotonic()-start)
            stats.append(row)
            print(row,flush=True)
    with timed(clock,"check"):
        values=[np.concatenate(a) for a in zip(*parts)]
        x,y,s=values[:3]
        keys,order=unique_order(x.astype(np.int64)*len(g)+y)
        known=np.zeros(len(x),bool)
        a,b,w=[np.load(chk/f"hit_{k}.npy",mmap_mode="r") for k in ("queries","targets","scores")]
        for i in range(0,len(a),2000000):
            z=slice(i,i+2000000)
            match,j=find(keys,order,a[z].astype(np.int64)*len(g)+b[z])
            if not np.array_equal(s[j],w[z][match]):
                raise ValueError("Inconsistent scoring")
            known[j]=True
        fields=("x","y","score","representative","rank","before","ungapped","coherent")
        np.savez(dest/"novel.npz",**{k:v[~known] for k,v in zip(fields,values)})
    write(dest/"verified.json",dict(dataset=d,job=os.environ["SLURM_JOB_ID"],clock=clock,
          code=digest(__file__),src=digest(HERE/"ungapped.c"),library=digest(lib),stats=stats,
          cpus=cpus,tail=tail,known=int(known.sum()),novel=int((~known).sum()),
          files={"novel.npz":digest(dest/"novel.npz")}))


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("dataset")
    p.add_argument("run")
    p.add_argument("--tail",action="store_true")
    args=p.parse_args()
    dest=REC/f"results/{args.run}"
    dest.mkdir(parents=True)
    run(args.dataset,dest,{},args.tail)
