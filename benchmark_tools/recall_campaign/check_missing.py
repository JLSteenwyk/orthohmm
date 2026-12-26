"""R098: profile multi-target profile reuse and require bit equality to R053."""
import argparse
import os
from pathlib import Path
import time
import numpy as np
from orthohmm import family_recovery as rec
from orthohmm.search import missing_taxa as mt
from orthohmm.search.sequences import SequenceStore
from common import REC,WORKING,digest,read,write,task_cpus,timed,frozen
from check_rescue import unique_order,find


def run(d,dest,clock,fallback):
    with timed(clock,"input"):
        cpus=task_cpus()
        root=frozen(d,"seq")
        chk=root/"out"/WORKING/"high_sensitivity_checkpoint"
        names=(chk/"gene_names.txt").read_text().splitlines()
        sp=np.load(chk/"gene_to_species.npy")
        ids={g:i for i,g in enumerate(names)}
        seq=np.load(REC/f"results/R001-{d}/seq.npy")
        lengths=np.load(REC/f"results/R003-{d}/trace.npz")["lengths"].astype(np.int32)
        store=SequenceStore.from_fasta_directory(root/"input",sorted(f.name for f in (root/"input").iterdir()))
        n=len(names)
        ref=REC/f"results/R053-{d}"
        meta=read(ref/"verified.json")
        if digest(ref/"novel.npz")!=meta["files"]["novel.npz"]:
            raise ValueError("Changed R053")
        expected=np.load(ref/"novel.npz")
    stages={}
    def wrap(module,name):
        original=getattr(module,name)
        def instrument(*args,**kwargs):
            start=time.monotonic()
            result=original(*args,**kwargs)
            delta=time.monotonic()-start
            stages[name]=delta+stages.get(name,0.)
            if name in ("coherent_targets","_score"):
                print(name,delta,flush=True)
            return result
        setattr(module,name,instrument)
    for mod,method in ((mt,"_database"),(mt,"_score"),(mt.secondary,"coherent_targets"),
             (mt.prefilter,"prepare_kmer_index"),(mt.engine,"_score_block"),
             (mt.engine,"build_profiles_batch"),(mt.engine,"batch_viterbi_multipair_c")):
        wrap(mod,method)
    if fallback:
        mt.prefilter._load_c_prefilter=lambda:(None,False)
        mt.engine.is_c_available=lambda:False
    with timed(clock,"search"):
        genes,masks=rec.representatives(seq,sp,lengths)
        (x,y,s),tested=mt.search(store,ids,sp,genes,masks,"BLOSUM62",1e-4,cpus)
    print("times",stages)
    with timed(clock,"readback"):
        if tested!=sum(row["n"] for row in meta["stats"]) or len(x)!=sum(row["hits"] for row in meta["stats"]):
            raise ValueError((tested,len(x)))
        keys,order=unique_order(x.astype(np.int64)*n+y)
        previous=np.zeros(len(keys),bool)
        q,t,w=[np.load(chk/f"hit_{field}.npy",mmap_mode="r") for field in ("queries","targets","scores")]
        for i in range(0,len(q),2000000):
            a=slice(i,i+2000000)
            mask,index=find(keys,order,q[a].astype(np.int64)*n+t[a])
            if not np.array_equal(w[a][mask],s[index]):
                raise ValueError("Recalibrated existing score")
            previous[index]=True
        novel=order[~previous[order]]
        wanted=unique_order(expected["x"].astype(np.int64)*n+expected["y"])[1]
        for k,actual in zip(("x","y","score"),(x,y,s)):
            if not np.array_equal(actual[novel],expected[k][wanted]):
                raise ValueError("New hit mismatch: "+k)
        print("verified",tested,len(s),previous.sum(),len(novel))
    path=Path(mt.__file__).parent
    write(dest/"verified.json",dict(dataset=d,job=os.environ["SLURM_JOB_ID"],clock=clock,stages=stages,
           cpus=cpus,fallback=fallback,script=digest(__file__),source=digest(ref/"verified.json"),
           app={name:digest(path/name) for name in ("missing_taxa.py","secondary.py","prefilter.py",
                    "evalue.py","engine.py","csrc/kmer_prefilter.c")},tested=tested,n=len(s),new=len(novel)))


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("dataset")
    p.add_argument("run")
    p.add_argument("--fallback",action="store_true")
    args=p.parse_args()
    dest=REC/f"results/{args.run}"
    dest.mkdir(parents=True)
    run(args.dataset,dest,{},args.fallback)
