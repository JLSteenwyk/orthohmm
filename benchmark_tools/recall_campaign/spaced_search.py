"""R185. One sparse spaced word + local support to nominate a candidate; retain HMM E-values."""
import ctypes as ct
import os
import sys
import time
import numpy as np

import orthohmm.orthohmm
import leidenalg._c_leiden
from orthohmm.search import secondary,prefilter,engine
from common import REC,HERE,digest,read,task_cpus,timed,write
from check_rescue import unique_order,find
from check_secondary import prepare
from sparse_search import representatives
from report import table


def reduced(batch):
    return prefilter._remap_flat(batch.flat_sequences,prefilter.REDUCED_ALPHA,len(batch.flat_sequences))


def rank(q,qr,t,cpu,lib):
    secondary._check_layout(q)
    secondary._check_layout(t)
    m=np.ascontiguousarray(engine.get_matrix("BLOSUM62"))
    if (not 1<=cpu<=256 or m.dtype!=np.int8 or m.shape!=(20,20) or
            qr.shape!=q.flat_sequences.shape or qr.dtype!=np.uint8 or not qr.flags.c_contiguous
            or max(q.num_sequences,t.num_sequences)>2**28 or
            max(q.lengths.max(initial=0),t.lengths.max(initial=0))>2**20):
        raise ValueError("Invalid score or batch layout")
    tr=reduced(t)
    if tr.shape!=t.flat_sequences.shape or tr.dtype!=np.uint8 or not tr.flags.c_contiguous:
        raise ValueError("Wrong target mapping")
    data=(q.flat_sequences,qr,q.offsets,q.lengths,t.flat_sequences,tr,t.offsets,t.lengths,m)
    args=[x.ctypes.data for x in data]
    call=ct.CDLL(str(lib)).spaced
    p,i=ct.c_void_p,ct.c_int32
    call.argtypes=(i,p,p,p,p,i,p,p,p,p,p,i,p)
    call.restype=i
    out=np.empty((q.num_sequences,3),np.int32)
    if call(q.num_sequences,*args[:4],t.num_sequences,*args[4:],cpu,out.ctypes.data):
        raise MemoryError("Spaced index")
    if np.any((out[:,0]<-1)|(out[:,0]>=t.num_sequences)):
        raise ValueError("Candidate index")
    return out


def search(q,t,picks,cpu):
    def nominated(query,target,threads,**kwargs):
        if query is not q or target is not t or threads!=cpu:
            raise ValueError("Different scoring batch")
        return picks[:,0]
    original = secondary.coherent_targets
    try:
        secondary.coherent_targets = nominated
        return secondary.search_missing(q,t,"BLOSUM62",cpu)
    finally:
        secondary.coherent_targets = original


def existing(chk,d,keys,order,score,n):
    found=np.zeros(len(score),np.uint8)
    if not len(score):
        return found
    q,t,w=[np.load(chk/f"hit_{field}.npy",mmap_mode="r") for field in ("queries","targets","scores")]
    def check(x,y,z,source):
        mask,index=find(keys,order,x.astype(np.int64)*n+y)
        if not np.array_equal(z[mask],score[index]):
            raise ValueError("Nonidentical HMM scores")
        found[index]|=source
    for i in range(0,len(q),2**21):
        a=slice(i,i+2**21)
        check(q[a],t[a],w[a],1)
    prior=REC/f"results/R053-{d}"
    if digest(prior/"novel.npz")!=read(prior/"verified.json")["files"]["novel.npz"]:
        raise ValueError("Changed second search")
    extra=np.load(prior/"novel.npz")
    check(extra["x"],extra["y"],extra["score"],2)
    if np.any(found==3):
        raise ValueError("Previous search overlap was not collapsed")
    return found


def run(name,dest):
    cpu=task_cpus()
    clock={}
    dest.mkdir()
    lib=REC/"spaced1.so"
    with timed(clock,"prepare"):
        if not engine.is_c_available() or engine.__file__.split("/")[-4]!="frozen01":
            raise ValueError("Require frozen01")
        chk,db,sp,targets=prepare(name)
        groups=np.load(REC/f"results/R001-{name}/seq.npy")
        genes,priority,masks=representatives(groups,sp,db.lengths,3)
        qr=reduced(db)
    result=[]
    stats=[]
    with timed(clock,"search"):
        for target,ids in targets:
            start=time.monotonic()
            tax=int(sp[ids[0]])
            mask=(masks[:,tax//64]&(np.uint64(1)<<np.uint64(tax%64)))==0
            active=genes[mask]
            q=secondary.SpeciesSequences("anchor",range(len(active)),db.flat_sequences,
                                        db.offsets[active],db.lengths[active])
            picks=rank(q,qr,target,cpu,lib)
            middle=time.monotonic()
            hits=search(q,target,picks,cpu)
            sig=hits.evalues<1e-4
            rows=hits.query_indices[sig]
            if not np.array_equal(hits.target_indices[sig],picks[rows,0]):
                raise ValueError("Changed nominee")
            result.append((active[rows],ids[hits.target_indices[sig]],hits.scores[sig],
                           priority[mask][rows],picks[rows,1],picks[rows,2],hits.evalues[sig]))
            stats.append(dict(taxon=tax,queries=len(active),scored=hits.candidate_count,significant=len(rows),
                              rank_s=middle-start,wall_s=time.monotonic()-start))
            print(stats[-1],flush=True)
    with timed(clock,"audit"):
        x,y,s,rank_id,value,span,e=[np.concatenate(v) for v in zip(*result)]
        keys,order=unique_order(x.astype(np.int64)*len(groups)+y)
        old=existing(chk,name,keys,order,s,len(groups))
        print("primary secondary new:",int((old==1).sum()),int((old==2).sum()),int((old==0).sum()))
        np.savez(dest/"hits.npz",x=x,y=y,score=s,representative=rank_id,local=value,
                 span=span,e=e,old=old)
        table(dest/"search.tsv",stats)
    write(dest/"verified.json",dict(dataset=name,job=os.environ["SLURM_JOB_ID"],clock=clock,cpus=cpu,
          source=digest(__file__),engine=digest(engine.__file__),lib=digest(lib),kernel=digest(HERE/"spaced.c"),
          files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
