"""R095. Compare ungapped, original and high-cost channels under common downstream rules."""
import argparse
import os
import time

import numpy as np
import orthohmm.orthohmm
import leidenalg._c_leiden
from orthohmm import recovery_evidence as rec

from common import REC,digest,write,timed
from combine_seeds import distinct,links_after
from joint import patches,joins,root_choices
from reference import Dataset
from report import table
from scores import Outcome,group_stats
from screen_bridge import get_hits
from screen_graft import plus
from screen_islands import controls
from screen_sparse import read_extra


def variants(d):
    def subset(z,take):
        return tuple(z[k][take] for k in ("x","y","score"))
    broad=read_extra(d,"R011")
    yield "k4",subset(broad,broad["rank"]==1)
    del broad
    z=read_extra(d,"R088")
    s=read_extra(d,"R053")
    baseline=subset(s,s["rank"]==1)
    yield "k6",baseline
    for tag,take in (("extended",z["rank"]==1),("two",z["rank"]<=2),
                     ("all",z["rank"]<=3),("supported",z["ungapped"]>=40),
                     ("strong",z["ungapped"]>=60),("adjacent",z["coherent"]>=2),
                     ("concordant",(z["rank"]==1)&(z["before"]==1))):
        chunk=subset(z,take)
        yield tag,chunk
        if tag in ("extended","all","strong"):
            yield "union_"+tag,distinct(d.n,(baseline,chunk))


def run(d,dest,clock):
    with timed(clock,"input"):
        pre,seq,can,phy,base=controls(d)
        initial=next(records for kind,records,_ in root_choices(d,can,phy,base["phy"]) if kind=="equal")
        lengths=np.load(REC/f"results/R003-{d.name}/trace.npz")["lengths"]
        hits=get_hits(d)
        split={}
        for mode,g,p in (("seq",seq,"mutual"),("phy",phy,"5copy-0-dense")):
            split[mode]=next(v for k,v in patches(d,mode,pre,seq,can,g) if k==p)
    rows=[]
    for method,extra in variants(d):
        with timed(clock,method):
            h=rec.leaders(d.sp,hits,extra)
            for mode,original,g,old in (("seq",seq,seq,base["seq"]),("phy",can,phy,initial)):
                data=links_after(d.sp,h,pre,original,g)
                copies,affected=split[mode]
                for name,(proposal,active) in joins(g,d.sp,data,lengths,mode):
                    t,c=time.monotonic(),time.process_time()
                    if np.any(active&affected):
                        raise ValueError("Overlapping repairs")
                    joint=np.where(affected,copies,proposal)
                    changed=active|affected
                    stats=group_stats(joint,d.sp)
                    for r,b,prior in zip(d.refs,base[mode],old):
                        after=plus(r,prior,g,joint,changed) if r.qfo and mode=="phy" else Outcome(r,groups=joint)
                        rows.append(dict(experiment=method+":"+name,mode=mode,endpoint=r.name,
                            **after.summary,**after.change(b),**stats,nextra=len(extra[0]),
                            wall_s=time.monotonic()-t,cpu_s=time.process_time()-c))
            del h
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
