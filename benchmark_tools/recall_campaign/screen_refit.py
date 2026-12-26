"""R093/4. Test incremental family HMM evidence, using full-family and organism calibration."""
import argparse
import os
import time

import numpy as np
from common import REC,timed,digest,write
from profile_joins import Criteria,project,link
from reference import Dataset
from report import table
from screen_combine import cache
from screen_graft import plus
from screen_islands import controls
from scores import Outcome
from scope import composition


def votes(seed,g,copy,allowed,size,masks,hit):
    owner,purity=project(seed,g)
    profile=hit["source"]
    target=hit["target"]
    a,b=owner[profile],g[target]
    keep=((a>=0)&allowed[a]&allowed[b]&~np.any(masks[a]&masks[b],axis=1)&(purity[profile]==1.))
    take=np.flatnonzero(keep)
    order=np.lexsort((profile[take],-hit["score"][take],target[take]))
    take=take[order]
    genes,start,count=np.unique(target[take],return_index=True,return_counts=True)
    idx=take[start]
    gap=np.ones(len(start))
    rivals=count>1
    gap[rivals]=1-hit["score"][take[start[rivals]+1]]/hit["score"][idx[rivals]]
    u,v=a[idx],b[idx]
    return dict(normalized=hit["score"][idx],source=u,target=v,ratio=gap,length=hit["length"][idx],
        key=np.minimum(u,v).astype(np.int64)*len(size)+np.maximum(u,v),whole=hit["global_e"][idx],
        singleton=size[v]==1,simple=(copy[u]==1)&(copy[v]==1),profile=profile[idx],x=genes)


def variants():
    for score in (0.,.5,1.):
        for length in (.5,.75):
            for label,opts in (("all",{}),("strict",dict(minimum=.3)),("majority",dict(support=.5)),
                        ("multiple",dict(min_votes=2)),("reciprocal",dict(two_way=True)),
                        ("global",{}),("single",{}),("orphan",{}),("both",{}),("verified",dict(minimum=.15))):
                yield label,Criteria(f"{label}_{score}_{length}",normalized=score,length=length,**opts)


def run(d,source,dest,clock):
    with timed(clock,"inputs"):
        pre,seq,can,phy,base=controls(d)
        hit=cache(d,source,"hits")
        seq0=cache(d,"R083","seq")
    rows=[]
    for mode,original in (("seq",seq0),("phy",cache(d,"R083","phy"))):
        with timed(clock,mode+"_evidence"):
            g=original["groups"]
            previous=[Outcome(r,pairs=original["keys"]) if mode=="phy" and r.qfo else Outcome(r,groups=g)
                      for r in d.refs]
            size,rich,high,mask=composition(g,d.sp)
            allowed=np.ones(len(size),bool)
            blocked=(np.bincount(seq)[seq]==1)&(np.bincount(pre)[pre]>1)
            if mode=="phy":
                blocked|=np.bincount(phy)[phy]!=np.bincount(can)[can]
            allowed[g[blocked]]=False
            info=votes(seq0["groups"],g,high,allowed,size,mask,hit)
            np.savez(dest/(mode+".npz"),**info)
        with timed(clock,mode+"_test"):
            for sub,p in variants():
                t,c=time.monotonic(),time.process_time()
                ok={"global":info["whole"]<1e-4,"single":info["simple"],
                    "orphan":info["singleton"],"both":~info["singleton"],
                    "verified":info["whole"]<1e-4}.get(sub)
                data=info if ok is None else {k:v[ok] for k,v in info.items()}
                new,changed,n,delta=link(g,mask,size,data,p)
                for r,b,prior in zip(d.refs,base[mode],previous):
                    after=plus(r,prior,g,new,changed) if r.qfo and mode=="phy" else Outcome(r,groups=new)
                    diff=after.change(prior)
                    rows.append(dict(experiment=p.name,mode=mode,endpoint=r.name,**after.summary,
                       **after.change(b),profile_tp=diff["added_tp"],profile_fp=diff["added_fp"],
                       profile_df=diff["delta_f1"],profile_dp=diff["delta_precision"],extra_pairs=n,joins=delta,
                       wall_s=time.monotonic()-t,cpu_s=time.process_time()-c))
    table(dest/"scores.tsv",rows)
    write(dest/"verified.json",dict(dataset=d.name,job=os.environ["SLURM_JOB_ID"],clock=clock,
          source=digest(__file__),channel=source,files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("dataset")
    p.add_argument("run")
    p.add_argument("source")
    args=p.parse_args()
    dest=REC/f"results/{args.run}"
    dest.mkdir(parents=True)
    clock={}
    with timed(clock,"dataset"):
        d=Dataset(args.dataset)
    run(d,args.source,dest,clock)
