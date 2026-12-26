"""R117. Can duplication conflicts be identified from support across independent taxa?"""
import argparse
import os
import numpy as np
from numba import njit
import orthohmm.orthohmm
import leidenalg._c_leiden
from orthohmm import recovery_evidence as evidence
from orthohmm.family_recovery import composition

from common import REC,write,digest
from copy_risk import features
from report import table
import screen_risk as study


@njit(cache=True)
def stability(g,new,sp,h,changed,n):
    counts=np.zeros((n,8),np.int64)
    for q in range(len(sp)):
        if not changed[q]:
            continue
        u=new[q]
        connections=0
        found=0
        for j in range(h.offsets[q],h.offsets[q+1]):
            k=h.target[j]
            if new[k]!=u or g[k]==g[q]:
                continue
            connections+=1
            confident=h.runner_up[j] <= .85*h.score[j]
            peer=evidence._find(sp,h,k,sp[q])
            reciprocal=peer!=-1 and h.target[peer]==q
            counts[u,0]+=reciprocal
            counts[u,1]+=not confident
            counts[u,2]+=h.runner_up[j]>0
            counts[u,3]+=reciprocal and confident
            rival=evidence._find(sp,h,q,sp[q])
            counts[u,4]+=rival>=0 and h.score[rival]>h.score[j]
            found+=confident
        counts[u,5]+=connections>0
        counts[u,6]+=found>0
        counts[u,7]+=found>=2
    return counts


def vetoes(g,new,active,sp,h):
    changed,d,v=features(g,new,active,sp,h)
    w=stability(g,new,sp,h,changed,len(d))
    num,external,decisive,internal,same,other,native=v.T
    reciprocal,ambiguous,competitor,mutual,stronger,seen,witness,repeated=w.T
    cs,ct,_=composition(g,sp)
    size,rich,_=composition(new,sp)
    exposure=np.bincount(new,weights=rich[new]-ct[g],minlength=len(d))
    # Within each multi-copy join, contrast distributed support with
    # fragile bridges. Counts are of directed gene-by-taxon observations.
    fragile={
        "no_reciprocal":reciprocal==0,
        "one_reciprocal":reciprocal<=2,
        "mutual":mutual==0,
        "all_weak":repeated==0,
        "competition":competitor>0,
        "ambiguous":ambiguous>0,
        "copy_better":stronger>0,
        "few_votes":internal<rich,
        "half_genes":2*witness<size,
        "minority":2*internal<exposure,
        "sparse":4*internal<exposure,
        "thin":10*internal<exposure,
        "poor_witness":(reciprocal==0)&(2*witness<size),
        "conflict":(ambiguous>0)|(external>0),
        "unsupported":(reciprocal==0)|(external>0),
        "ambiguous_sparse":(competitor>0)&(4*internal<exposure),
    }
    yield "unrestricted",np.zeros(len(sp),bool)
    for name,mask in fragile.items():
        for level in (1,2):
            yield str(level)+"_"+name,changed&((d>=level)&mask)[new]


def trials(pre,g,can,sp,lengths,h,mode):
    plan=study.rec.RecoveryPlan.prepare(sp,pre,can,lengths,h,phylogenetic=mode=="phy")
    joined,active=plan.recover(g)
    # Each guard rolls back a whole joined group. The core partition
    # acts independently per group, so only two passes are necessary.
    if mode=="seq":
        baseline=study.cores.separate_cores(g,sp,h)
        current=study.cores.separate_cores(joined,sp,h)
    else:
        baseline,current=g,joined
    for name,reject in vetoes(g,joined,active,sp,h):
        yield name,np.where(reject,baseline,current)


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("dataset")
    p.add_argument("run")
    args=p.parse_args()
    dest=REC/f"results/{args.run}"
    dest.mkdir(parents=True)
    study.trials=trials
    clock={}
    records=study.simulations(clock) if args.dataset=="dev" else study.real(args.dataset,clock)
    table(dest/"scores.tsv",records)
    write(dest/"verified.json",dict(dataset=args.dataset,clock=clock,job=os.environ["SLURM_JOB_ID"],
          code=digest(__file__),driver=digest(study.__file__),source="R083,R053,R034,R102",
          files={p.name:digest(p) for p in dest.iterdir()}))
