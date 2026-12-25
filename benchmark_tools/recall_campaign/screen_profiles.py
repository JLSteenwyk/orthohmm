"""Test profile evidence independently of adding more sequence-sequence hits."""
import argparse
import os
import resource
import time

import numpy as np

from common import REC,digest,timed,write
from bridge import composition
from reference import Dataset
from profile_joins import propose,link,designs
from report import table
from scores import Outcome
from screen_graft import plus
from screen_islands import controls


def run(d,dest,clock):
    with timed(clock,"control"):
        pre,seq,can,phy,before=controls(d)
        p=REC/f"results/R001-{d.name}"
        h=dict(np.load(p/"profile_hits.npz"))
        seed=np.load(p/"multipass.npy")
        lengths=np.load(REC/f"results/R003-{d.name}/trace.npz")["lengths"]
    rows=[]
    for mode,groups in (("seq",seq),("phy",phy)):
        with timed(clock,"votes_"+mode):
            size,rich,copy,mask=composition(groups,d.sp)
            v=propose(pre,seed,groups,d.sp,lengths,h,size,rich,mask)
            if mode=="phy":
                full=np.bincount(can)[can]==size[groups]
                allowed=np.zeros(len(size),bool)
                allowed[groups[full]]=True
                use=allowed[v["source"]]&allowed[v["target"]]
                v={k:w[use] for k,w in v.items()}
            np.savez(dest/f"{mode}.npz",**v)
            print(mode,len(v["x"]),"external eligible profile votes")
        with timed(clock,"rules_"+mode):
            for rule in designs():
                w,c=time.monotonic(),time.process_time()
                new,changed,n,delta=link(groups,mask,size,v,rule)
                w,c=time.monotonic()-w,time.process_time()-c
                results=[]
                for r,original in zip(d.refs,before[mode]):
                    after=plus(r,original,groups,new,changed) if r.qfo and mode=="phy" else Outcome(r,groups=new)
                    diff=after.change(original)
                    if diff["lost_tp"] or diff["removed_fp"]:
                        raise ValueError("Lost a prior call")
                    results.append((diff["added_tp"],diff["added_fp"]))
                    rows.append(dict(experiment=rule.name,mode=mode,endpoint=r.name,
                        **after.summary,**diff,new_pairs=n,affected=int(changed.sum()),group_delta=-delta,
                        wall_s=w,cpu_s=c,process_hwm_kib=resource.getrusage(0).ru_maxrss))
                print(mode,rule.name,n,results,flush=True)
    table(dest/"scores.tsv",rows)
    write(dest/"verified.json",dict(dataset=d.name,job=os.environ["SLURM_JOB_ID"],clock=clock,
        script=digest(__file__),files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("dataset")
    p.add_argument("run")
    args=p.parse_args()
    dest=REC/f"results/{args.run}"
    dest.mkdir(parents=True)
    clock={}
    with timed(clock,"input"):
        d=Dataset(args.dataset)
    run(d,dest,clock)
