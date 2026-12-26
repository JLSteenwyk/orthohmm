"""R089. Re-project profile hits onto the restored families; do not iterate unboundedly."""
import argparse
import os
import time

import numpy as np
from common import REC,write,digest,timed
from reference import Dataset
from report import table
from screen_combine import cache
from screen_graft import plus
from screen_islands import controls
from profile_joins import propose,link,designs
from scope import composition
from scores import Outcome


def run(d,dest,clock):
    with timed(clock,"inputs"):
        pre,seq,can,phy,base=controls(d)
        old=REC/f"results/R001-{d.name}"
        seed=np.load(old/"multipass.npy")
        h=dict(np.load(old/"profile_hits.npz"))
        lengths=np.load(REC/f"results/R003-{d.name}/trace.npz")["lengths"]
    rows=[]
    for mode,basis in (("seq",seq),("phy",phy)):
        with timed(clock,mode+"_evidence"):
            prior=cache(d,"R083",mode)
            g=prior["groups"]
            current=[Outcome(r,pairs=prior["keys"]) if r.qfo and mode=="phy" else Outcome(r,groups=g) for r in d.refs]
            size,rich,copy,mask=composition(g,d.sp)
            blocked=prior["islands"].copy()
            if mode=="phy":
                blocked|=np.bincount(can)[can]!=np.bincount(phy)[phy]
            data=propose(pre,seed,g,d.sp,lengths,h,size,rich,mask)
            allow=np.ones(len(size),bool)
            allow[g[blocked]]=False
            valid=allow[data["source"]]&allow[data["target"]]
            data={k:v[valid] for k,v in data.items()}
            np.savez(dest/(mode+".npz"),**data)
        with timed(clock,mode+"_fit"):
            for p in designs():
                t,c=time.monotonic(),time.process_time()
                new,changed,npairs,njoins=link(g,mask,size,data,p)
                for r,b,old in zip(d.refs,base[mode],current):
                    result=plus(r,old,g,new,changed) if r.qfo and mode=="phy" else Outcome(r,groups=new)
                    step=result.change(old)
                    rows.append(dict(experiment=p.name,mode=mode,endpoint=r.name,**result.summary,
                      **result.change(b),profile_tp=step["added_tp"],profile_fp=step["added_fp"],
                      profile_df=step["delta_f1"],profile_dp=step["delta_precision"],
                      extra_pairs=npairs,joins=njoins,wall_s=time.monotonic()-t,cpu_s=time.process_time()-c))
    table(dest/"scores.tsv",rows)
    write(dest/"verified.json",dict(dataset=d.name,job=os.environ["SLURM_JOB_ID"],clock=clock,
          source=digest(__file__),files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("dataset")
    p.add_argument("run")
    args=p.parse_args()
    dest=REC/f"results/{args.run}"
    dest.mkdir(parents=True)
    clock={}
    with timed(clock,"dataset"):
        d=Dataset(args.dataset)
    run(d,dest,clock)
