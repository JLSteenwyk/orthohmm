"""R133-134. Distinguish evidence from multiple taxa vs many copies in one taxon."""
import argparse
import os
import numpy as np
import orthohmm.orthohmm
import leidenalg._c_leiden
from orthohmm.family_recovery import composition
from common import REC,digest,write
from report import table
import screen_risk as study


def votes(h,groups):
    out=[]
    for i in range(0,len(groups),16384):
        stop=min(len(groups),i+16384)
        rows=slice(h.offsets[i],h.offsets[stop])
        q=np.repeat(np.arange(i,stop,dtype=np.int32),np.diff(h.offsets[i:stop+1]))
        y=h.target[rows]
        keep=(groups[q]!=groups[y])&(h.runner_up[rows]<=.85*h.score[rows])
        out.append(np.stack((q[keep],y[keep])))
    return np.concatenate(out,axis=1)


def vetoes(g,new,sp,active,edges):
    sizes,rich,_=composition(new,sp)
    width=int(sp.max())+1
    cs,ct,_=composition(g,sp)
    n=len(sizes)
    _,first=np.unique(g,return_index=True)
    sources=first[cs[g[first]]>ct[g[first]]]
    multi=np.bincount(new[sources],minlength=n)>=2
    eligible=multi[new]&~active
    q,y=edges
    use=eligible[q]&(new[q]==new[y])
    q,y=q[use],y[use]
    count=np.bincount(new[q],minlength=n)
    def breadth(x):
        return np.bincount(np.unique(new[x].astype(np.int64)*width+sp[x])//width,minlength=n)
    def support(x):
        return np.bincount(new[np.unique(x)],minlength=n)
    both=np.r_[q,y]
    cover=breadth(both)
    represented=breadth(q)
    seen=support(both)
    repeated=eligible.nonzero()[0]
    keys=new.astype(np.int64)*width+sp
    _,inverse,frequency=np.unique(keys[repeated],return_inverse=True,return_counts=True)
    paralog=repeated[frequency[inverse]>1]
    duplicated=breadth(paralog)
    copysupport=breadth(np.intersect1d(paralog,both))
    independent=np.unique(np.minimum(keys[q],keys[y])*width+np.maximum(sp[q],sp[y]))
    taxa_pairs=np.bincount(independent//(width*width),minlength=n)
    checks={
       "few_votes":count<rich,
       "few_genes":seen<rich,
       "copy_taxa":copysupport<duplicated,
       "copy_taxa_sparse":(copysupport<duplicated)&(count<rich),
       "few_supports":2*seen<sizes,
       "sparse_taxa":2*cover<rich,
       "missing_taxa":cover<rich,
       "missing_sparse":(cover<rich)&(count<rich),
       "unsupported":2*represented<rich,
       "tree_size":taxa_pairs+1<rich,
       "few_pairs":2*taxa_pairs<rich,
       "minority":2*count<sizes,
       "copies_unconfirmed":seen+rich<sizes,
       "few_and_thin":(count<rich)&(2*seen<sizes),
       "few_and_unseen":(count<rich)&(2*represented<rich),
       "few_and_sparse":(count<rich)&(2*taxa_pairs<rich),
       "voting_detail":(2*count<sizes+rich)&(cover<rich),
    }
    for label,reject in checks.items():
        yield label,eligible&reject[new]


def trials(pre,g,can,sp,lengths,h,mode):
    plan=study.rec.RecoveryPlan.prepare(sp,pre,can,lengths,h,phylogenetic=mode=="phy")
    joined,active=plan.recover(g)
    if mode=="seq":
        base=study.cores.separate_cores(g,sp,h)
        main=study.cores.separate_cores(joined,sp,h)
    else:
        base,main=g,joined
    yield "unrestricted",main
    edges=votes(h,can)
    for label,mask in vetoes(g,joined,sp,active,edges):
        yield label,np.where(mask,base,main)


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
