"""R048: verify the new application search independently against R025."""
import argparse
import os
from pathlib import Path
import time

import numpy as np

from orthohmm.search import secondary,prefilter
from common import REC,WORKING,digest,read,write,task_cpus,timed,frozen
from check_rescue import unique_order,find
from rescue_search import SpeciesSequences,stack
from sparse_search import representatives


def prepare(d):
    root=frozen(d,"seq")
    checkpoint=root/"out"/WORKING/"high_sensitivity_checkpoint"
    names=(checkpoint/"gene_names.txt").read_text().splitlines()
    sp=np.load(checkpoint/"gene_to_species.npy")
    ids={g:i for i,g in enumerate(names)}
    sets=[SpeciesSequences.from_fasta(f,f.name) for f in sorted((root/"input").iterdir())]
    genes=stack(sets)
    order=np.array([ids[g] for g in genes.ids],np.int32)
    if not np.array_equal(np.sort(order),np.arange(len(names))):
        raise ValueError("Wrong IDs")
    loc=np.argsort(order)
    genes.offsets=genes.offsets[loc]
    genes.lengths=genes.lengths[loc]
    genes.ids=names
    return checkpoint,genes,sp,[(f,np.array([ids[g] for g in f.ids],np.int32)) for f in sets]


def run(d,dest,clock,fallback,reduced=False):
    with timed(clock,"load"):
        cpus=task_cpus()
        root=Path(secondary.__file__).parent
        lib,available=prefilter._load_c_prefilter()
        symbol="coherent_reduced_targets_c" if reduced else "coherent_targets_c"
        if not available or not hasattr(lib,symbol):
            raise ValueError("Application seed kernel missing")
        if fallback:
            prefilter._load_c_prefilter=lambda:(None,False)
        chk,db,sp,targets=prepare(d)
        seq=np.load(REC/f"results/R001-{d}/seq.npy")
        genes,rank,masks=representatives(seq,sp,db.lengths,3)
        n=len(seq)
        ref=REC/f"results/{'R053' if reduced else 'R025'}-{d}"
        kwargs={}
        if reduced:
            kwargs["reduced_codes"]=prefilter._remap_flat(db.flat_sequences,prefilter.REDUCED_ALPHA,len(db.flat_sequences))
        meta=read(ref/"verified.json")
        if digest(ref/"novel.npz")!=meta["files"]["novel.npz"]:
            raise ValueError("R025 artifacts changed")
        expected=np.load(ref/"novel.npz")
    parts=[]
    with timed(clock,"search"):
        for (target,ids),row in zip(targets,meta["stats"],strict=True):
            t=time.monotonic()
            taxon=int(sp[ids[0]])
            use=(masks[:,taxon//64]&(np.uint64(1)<<np.uint64(taxon%64)))==0
            active=genes[use]
            q=SpeciesSequences("queries",range(len(active)),db.flat_sequences,
                               db.offsets[active],db.lengths[active])
            hits=secondary.search_missing(q,target,"BLOSUM62",cpus,**kwargs)
            sig=hits.evalues<1e-4
            if (taxon,len(active),hits.candidate_count,int(sig.sum()))!=tuple(
                   row[k] for k in ("taxon","queries","n" if reduced else "candidates","hits")):
                raise ValueError("Different prefilter or significant hit counts")
            parts.append((active[hits.query_indices[sig]],ids[hits.target_indices[sig]],hits.scores[sig]))
            print(taxon,hits.candidate_count,sig.sum(),time.monotonic()-t,flush=True)
    with timed(clock,"readback"):
        x,y,s=[np.concatenate(v) for v in zip(*parts)]
        keys,order=unique_order(x.astype(np.int64)*n+y)
        previous=np.zeros(len(keys),bool)
        q,t,w=[np.load(chk/f"hit_{field}.npy",mmap_mode="r") for field in ("queries","targets","scores")]
        for i in range(0,len(q),2000000):
            a=slice(i,i+2000000)
            mask,index=find(keys,order,q[a].astype(np.int64)*n+t[a])
            if not np.array_equal(w[a][mask],s[index]):
                raise ValueError("Recalibrated existing score")
            previous[index]=True
        for k,actual in zip(("x","y","score"),(x,y,s)):
            if not np.array_equal(actual[~previous],expected[k]):
                raise ValueError("New hit mismatch: "+k)
        print("verified",len(s),previous.sum(),(~previous).sum(),flush=True)
    write(dest/"verified.json",dict(dataset=d,job=os.environ["SLURM_JOB_ID"],clock=clock,
           cpus=cpus,fallback=fallback,reduced=reduced,script=digest(__file__),source=digest(ref/"verified.json"),
           app={name:digest(root/name) for name in ("secondary.py","prefilter.py","engine.py",
                         "csrc/kmer_prefilter.c","csrc/kmer_prefilter.so")},n=len(s),new=int((~previous).sum())))


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("dataset")
    p.add_argument("run")
    p.add_argument("--fallback",action="store_true")
    p.add_argument("--reduced",action="store_true")
    args=p.parse_args()
    dest=REC/f"results/{args.run}"
    dest.mkdir(parents=True)
    run(args.dataset,dest,{},args.fallback,args.reduced)
