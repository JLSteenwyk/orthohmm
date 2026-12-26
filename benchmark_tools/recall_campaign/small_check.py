"""Measure exact vectorized vs sparse JIT ranking on a bounded workload."""
import argparse
import os
import numpy as np
from orthohmm import family_recovery as rec
from orthohmm.accuracy import load_accuracy_checkpoint
from orthohmm.recovery_pipeline import read_labels
from orthohmm.search.sequences import SequenceStore
from orthohmm.search import missing_taxa
from common import REC,SPEED,WORKING,read,timed,digest,write,task_cpus
import small_ranks


def prepare(data):
    path=data/"out"/WORKING
    names,sp,x,y,s=load_accuracy_checkpoint(path/"high_sensitivity_checkpoint")
    sp=np.asarray(sp,np.int32)
    seq=read_labels(path/"orthohmm_edges_clustered.txt",names)
    ids={g:i for i,g in enumerate(names)}
    store=SequenceStore.from_fasta_directory(data/"input",sorted(f.name for f in (data/"input").iterdir()))
    lengths=np.empty(len(ids),np.int32)
    for _,gene,ln in store.get_gene_lengths():
        lengths[ids[gene]]=ln
    genes,masks=rec.representatives(seq,sp,lengths)
    extra,n=missing_taxa.search(store,ids,sp,genes,masks,"BLOSUM62",1e-4,task_cpus())
    return seq,sp,lengths,(x,y,s),extra


def evaluate(d,dest,clock):
    data=SPEED/f"head35/panel/b1-{d}-new-seq"
    with timed(clock,"load"):
        seq,sp,lengths,hits,extra=prepare(data)
        size,rich,masks=rec.composition(seq,sp)
        # Also exercise isolated copy links irrespective of the original split.
        fake=seq.copy()
        fake[size[seq]==1]=0
    with timed(clock,"small"):
        rank=small_ranks.ranked(sp,hits,extra)
        links,copies=small_ranks.collect(sp,rank,seq,fake,size,masks)
    with timed(clock,"sparse"):
        old=rec.evidence.leaders(sp,hits,extra)
        prior,pairs=rec.evidence.collect(sp,old,seq,fake,size,masks)
    for a,b in zip((*rank,*links,*copies),(*old,*prior,*pairs),strict=True):
        if a.dtype!=b.dtype or not np.array_equal(a,b):
            raise ValueError((a.shape,b.shape,a.dtype,b.dtype))
    for phylogenetic in (False,True):
        plan=rec.RecoveryPlan(sp,seq,lengths,links,copies,phylogenetic)
        original=rec._unite,rec._single_copy
        try:
            with timed(clock,"small_plan_"+str(phylogenetic)):
                rec._unite,rec._single_copy=(f.py_func for f in original)
                new,active=plan.recover(seq)
        finally:
            rec._unite,rec._single_copy=original
        with timed(clock,"sparse_plan_"+str(phylogenetic)):
            g,selected=plan.recover(seq)
        if not np.array_equal(new,g) or not np.array_equal(active,selected):
            raise ValueError("Different plans")
    print("exact",len(sp),len(hits[0]),len(rank.target),len(links.left),len(copies[0]))
    write(dest/"verified.json",dict(job=os.environ["SLURM_JOB_ID"],dataset=d,clock=clock,
        source=digest(__file__),small=digest(small_ranks.__file__),hits=len(hits[0]),genes=len(sp),
        leader_slots=len(rank.target),joins=len(links.left),copy_edges=len(copies[0]),files={}))


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("dataset")
    p.add_argument("run")
    args=p.parse_args()
    dest=REC/f"results/{args.run}"
    dest.mkdir(parents=True)
    evaluate(args.dataset,dest,{})
