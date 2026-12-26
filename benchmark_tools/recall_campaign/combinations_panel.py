"""R211: independently add within-clade membership, shattered links and event calls."""
from itertools import product
import os
import sys
import numpy as np
import orthohmm.orthohmm
import leidenalg._c_leiden

import ancestral as m
from common import REC,write,digest,timed
from reference import Dataset,contains
from report import table
from screen_bridge import get_hits
from screen_combine import cache
from screen_graft import mapping
from screen_islands import controls
from scores import Outcome,fragmentation,group_stats,paired
from stages import checked
from stress_cli import validate
import teacher_merge as lm
import teacher_votes as lv
from teacher_fit import OPTIONS


def memberships(phy,pre,seq,can,g,sp,lca,lengths,hits):
    z=m.identify(phy,pre,seq,can,g,sp,lca,lengths,hits)
    rule=next(p for p in m.policies() if p.label=="ratio_0.0_0.0")
    x,y=m.edges(z,rule)
    return m.join(x,y,z["size"],rule.isolated,rule.cap)[g]


def learned(g,sp,pred):
    free=~pred["prior"]
    x,y=np.divmod(pred["pairs"],len(g))
    values=np.minimum.reduce([pred[k] for k in OPTIONS])
    margin=(values-lv.rival(x,y,sp,values))[free]
    index,count=lv.between(x[free],y[free],g)
    s=values[free]
    use=lv.proposals(s,margin,index,count,.9)["all_strong"]
    keys=pred["pairs"][free]
    z=np.flatnonzero(use)
    order=z[np.lexsort((keys[z],-s[z]))]
    after,extra,_=lm.selected(g,keys,lm.inventory(g,sp,keys),order,2)
    return after,extra


def validate_partition(g,target):
    if not np.isin(target,g).all():
        raise ValueError("New group ids")
    mapping=np.full(g.max()+1,-1,np.int32)
    mapping[g]=target
    if not np.array_equal(mapping[g],target) or not np.array_equal(mapping[target],target):
        raise ValueError("Invalid or split parent")
    active=np.zeros(len(mapping),bool)
    active[g[g!=target]]=True
    active[target[g!=target]]=True
    return active


def factorial(g,membership,learned,links,events):
    active=validate_partition(g,membership)
    if np.any(active&validate_partition(g,learned)):
        raise ValueError("Overlapping membership and learned sources")
    if np.intersect1d(links,events).size:
        raise ValueError("Non-disjoint gains")
    for a,b,c in product((0,1),repeat=3):
        name="M%dL%dT%d"%(a,b,c)
        groups=np.where(active[g],membership,learned if b else g) if a else learned if b else g
        calls=np.sort(np.r_[links if b else links[:0],events if c else events[:0]])
        yield name,groups,calls


def summarize(d,original,source,variants,dest):
    g,keys=source["groups"],source["keys"]
    control=[Outcome(r,pairs=keys) if r.qfo else Outcome(r,groups=g) for r in d.refs]
    results=[]
    intervals=[]
    concentration=[]
    for method,new,extra in variants:
        x,y=np.divmod(extra,d.n)
        if (np.any(d.sp[x]==d.sp[y]) or np.any(new[x]!=new[y]) or contains(keys,extra).any()
            or np.any(np.diff(extra)<=0)):
            raise ValueError("Inconsistent extra pairs")
        native=np.sort(np.r_[keys,extra])
        counts=group_stats(new,d.sp)
        for r,base,previous in zip(d.refs,original,control):
            after=Outcome(r,pairs=native) if r.qfo else Outcome(r,groups=new)
            change=after.change(previous)
            if change["lost_tp"] or change["removed_fp"]:
                raise ValueError("Lost existing relationships")
            results.append(dict(experiment=method,mode="phy",endpoint=r.name,**after.summary,
                  **after.change(base),**counts,**fragmentation(r,new),native=len(native),
                  extra_pairs=len(extra),**{"vs_selected_"+k:v for k,v in change.items()}))
            if method=="M1L1T1":
                interval=paired(r,previous,after)
                if interval:
                    gains=after.counts-previous.counts
                    for i,k in enumerate(("precision","recall","f1")):
                        intervals.append(dict(endpoint=r.name,metric=k,low=interval[0][i],
                           delta=change["delta_"+k],high=interval[1][i]))
                    concentration.append(dict(endpoint=r.name,families=len(gains),
                           improved=int(np.count_nonzero(gains[:,0]>0)),new_fp=int(np.count_nonzero(gains[:,1]>0)),
                           most_added_tp=gains[:,0].max(),added_tp=gains[:,0].sum(),added_fp=gains[:,1].sum()))
    table(dest/"scores.tsv",results)
    table(dest/"intervals.tsv",intervals)
    table(dest/"families.tsv",concentration)


def run(d,dest):
    dest.mkdir()
    validate()
    clock={}
    with timed(clock,"data"):
        pre,seq,can,phy,before=controls(d)
        source=cache(d,"R135","phy")
        g=source["groups"]
        pred=cache(d,"R207","predictions")
        lengths=checked(REC/f"results/R003-{d.name}","trace.npz","trace")["lengths"]
        extra=cache(d,"R210","proposal")["keys"]
    with timed(clock,"M"):
        groups=memberships(phy,pre,seq,can,g,d.sp,mapping(d),lengths,get_hits(d))
    with timed(clock,"L"):
        assigned,links=learned(g,d.sp,pred)
    with timed(clock,"score"):
        np.savez(dest/"overlay.npz",groups=groups,assigned=assigned,links=links,events=extra)
        summarize(d,before["phy"],source,factorial(g,groups,assigned,links,extra),dest)
    write(dest/"verified.json",dict(dataset=d.name,job=os.environ["SLURM_JOB_ID"],clock=clock,
          code=digest(__file__),files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(Dataset(sys.argv[1]),REC/"results"/sys.argv[2])
