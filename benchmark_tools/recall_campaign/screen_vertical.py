"""R080/81. Substitute species-postorder repair for isolated-copy recovery in R069."""
import argparse
import os
import time

import numpy as np
from common import REC,digest,timed,write
from joint import root_choices,joins
from partition import component_hits
from reference import Dataset
from report import table
from screen_bridge import get_hits
from screen_combine import cache
from screen_coherent import seed_evidence
from screen_graft import mapping,plus
from screen_inparalogs import addition
from screen_islands import controls
from scores import Outcome
import vertical as v


def underlying(d,phy,can,before,source="R055",join="either_matched"):
    lengths=np.load(REC/f"results/R003-{d.name}/trace.npz")["lengths"]
    original=next(original for name,original,count in root_choices(d,can,phy,before) if name=="equal")
    data=cache(d,source,"phy3")
    groups,changed=next(row for name,row in joins(phy,d.sp,data,lengths,"phy") if name==join)
    initial=[plus(r,b,phy,groups,changed) if r.qfo else Outcome(r,groups=groups) for r,b in zip(d.refs,original)]
    return groups,changed,initial


def run(d,dest,clock,multi):
    with timed(clock,"prepare"):
        pre,seq,can,phy,base=controls(d)
        before=base["phy"]
        g,changed,initial=underlying(d,phy,can,before)
        lca=mapping(d)
        if multi:
            for k in range(int(d.sp.max())+1,len(lca)):
                leaves=np.flatnonzero(lca[k,:int(d.sp.max())+1]==k)
                u=lca[np.ix_(leaves,leaves)]<k
                if len(np.unique(u,axis=0))!=2:
                    raise ValueError("Multicopy screen requires binary species tree")
        x,y,w,_=seed_evidence(d)
        genes,nodes=v.stem(d.sp,can,x,y,w,lca)
        if changed[genes].any():
            raise ValueError("Previous intervention touches eligible genes")
        internal=None
        if multi and len(genes):
            region=np.full(d.n,-1,np.int32)
            region[genes]=pre[genes]
            x,y,score,_=component_hits(region,get_hits(d))
            internal=(np.searchsorted(genes,x),np.searchsorted(genes,y),score)
    rows=[]
    for rule in v.rules(multi):
        t,c=time.monotonic(),time.process_time()
        roots,keys,ne=v.infer(d.n,genes,nodes,rule,internal)
        new=g.copy()
        new[genes]=g[roots]
        if (np.any(pre[genes]!=pre[roots]) or np.any(d.sp[keys//d.n]==d.sp[keys%d.n])
            or np.any(new[keys//d.n]!=new[keys%d.n])):
            raise ValueError("Contaminated component")
        results=[]
        for ref,start,old in zip(d.refs,before,initial):
            after=addition(ref,old,keys) if ref.qfo else Outcome(ref,groups=new)
            changes=after.change(start)
            results.append((changes["added_tp"],changes["added_fp"]))
            rows.append(dict(experiment=rule.name,mode="phy",endpoint=ref.name,**after.summary,**changes,
                      new_copies=ne,extra_native=len(keys),wall_s=time.monotonic()-t,cpu_s=time.process_time()-c))
        print(rule.name,len(keys),ne,results,flush=True)
    table(dest/"scores.tsv",rows)
    write(dest/"verified.json",dict(job=os.environ["SLURM_JOB_ID"],dataset=d.name,clock=clock,
         code=digest(__file__),policy=digest(v.__file__),multi=multi,files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("dataset")
    p.add_argument("run")
    p.add_argument("--multi",action="store_true")
    args=p.parse_args()
    dest=REC/f"results/{args.run}"
    dest.mkdir(parents=True)
    clock={}
    with timed(clock,"dataset"):
        d=Dataset(args.dataset)
    run(d,dest,clock,args.multi)
