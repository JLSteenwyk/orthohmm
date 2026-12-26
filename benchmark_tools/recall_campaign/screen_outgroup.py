"""R169. A post-freeze development experiment; never score the confirmation sets here."""
import argparse
import os
import time

import numpy as np
import outgroup as model

from common import REC, timed, write, digest
from reference import Dataset, contains
from report import table
from scores import Outcome, group_stats, fragmentation
from screen_bridge import get_hits
from screen_combine import cache
from screen_graft import mapping
from screen_inparalogs import addition
from screen_islands import controls
from stages import checked


def proposals(d, plan, g, tree):
    for kind, use in model.policies(plan):
        for stars in (True, False):
            before = time.monotonic(), time.process_time()
            take = list(model.choose(plan, use, stars))
            new, extra = model.insert(plan,g,d.sp,tree,take)
            cost = dict(wall_s=time.monotonic()-before[0],cpu_s=time.process_time()-before[1])
            yield kind+("_star" if stars else "_single"),new,extra,len(take),cost


def score(d, dest, source, old, variants):
    g, prior = source["groups"],source["keys"]
    current = [Outcome(r,pairs=prior) if r.qfo else Outcome(r,groups=g) for r in d.refs]
    output = []
    for name,new,extra,joins,cost in variants:
        x,y = np.divmod(extra,d.n)
        if (np.any(np.diff(extra)<=0) or contains(prior,extra).any()
            or np.any(d.sp[x]==d.sp[y]) or np.any(g[x]==g[y]) or np.any(new[x]!=new[y])):
            raise ValueError("Not unique additional cross-species pairs")
        n = np.bincount(g)
        to = np.empty(len(n),g.dtype)
        to[g] = new
        if np.any(to[g]!=new):
            raise ValueError("Prior membership lost")
        stats = group_stats(new,d.sp)
        if stats["groups"] != np.count_nonzero(n)-joins:
            raise ValueError("Added wrong number of joins")
        for r,control,ref in zip(d.refs,old,current):
            run = addition(r,ref,extra) if r.qfo else Outcome(r,groups=new)
            change = run.change(ref)
            if change["lost_tp"] or change["removed_fp"]:
                raise ValueError("Unexpected change to previous predictions")
            output.append(dict(experiment=name,mode="phy",endpoint=r.name,**run.summary,
                 **run.change(control),**stats,**fragmentation(r,new),native=len(prior)+len(extra),
                 joins=joins,extra_pairs=len(extra),**{"vs_selected_"+k:v for k,v in change.items()},**cost))
    table(dest/"scores.tsv",output)


def screen(d,dest,clock):
    with timed(clock,"baseline"):
        pre,_,can,_,controls_by_mode=controls(d)
        chosen=cache(d,"R135","phy")
        tree=mapping(d)
        lengths=checked(REC/f"results/R003-{d.name}","trace.npz","trace")["lengths"]
    with timed(clock,"identify"):
        plan=model.features(d.sp,pre,can,chosen["groups"],tree,lengths,get_hits(d))
        np.savez(dest/"plan.npz",**plan)
        print(len(plan["genes"]),len(plan["child"]))
    with timed(clock,"screen"):
        score(d,dest,chosen,controls_by_mode["phy"],proposals(d,plan,chosen["groups"],tree))
    write(dest/"verified.json",dict(dataset=d.name,clock=clock,job=os.environ["SLURM_JOB_ID"],
          code=digest(__file__),method=digest(model.__file__),files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("dataset",choices=("ob","three","qfo"))
    p.add_argument("run")
    a=p.parse_args()
    dest=REC/f"results/{a.run}"
    dest.mkdir(parents=True)
    clock={}
    with timed(clock,"load"):
        d=Dataset(a.dataset)
    screen(d,dest,clock)
