"""Reconstruct a chosen developmental configuration and audit set-level agreement."""
import argparse
import os

import numpy as np
from numba import njit

from common import HERE,REC,digest,equivalent,write,timed
from checkpoints import CHECKPOINTS
from joint import joins,patches
from panel import rows
from reference import Dataset
from report import table
from root_family import consistent
from scope import composition
from screen_combine import cache
from screen_islands import controls
from scores import group_stats,Outcome,paired,fragmentation


@njit(cache=True)
def extra_pairs(n,old,g,sp,chosen):
    sub=chosen[np.argsort(g[chosen])]
    keys=[]
    for i in range(len(sub)):
        x=sub[i]
        for j in range(i+1,len(sub)):
            y=sub[j]
            if g[x]!=g[y]:
                break
            if old[x]!=old[y]:
                if sp[x]==sp[y]:
                    raise ValueError("A bridge reintroduced a copy")
                keys.append(min(x,y)*n+max(x,y))
    return np.array(keys,dtype=np.int64)


def root(d,can,phy,policy):
    basic=cache(d,"R033c","control")
    if not equivalent(phy,basic["groups"]):
        raise ValueError("Mismatched root control")
    if policy=="original":
        return basic["keys"]
    if policy!="equal":
        raise ValueError(policy)
    midpoint=cache(d,"R033c","midpoint")
    eligible=consistent(can,phy,midpoint["groups"])
    native=basic["keys"]
    alt=midpoint["keys"]
    return np.sort(np.r_[native[~eligible[can[native//d.n]]],alt[eligible[can[alt//d.n]]]])


def attribute(d,ref,old,after,groups,pre,can):
    ev=cache(d,"R005",ref.name)
    masks=composition(groups,d.sp)[3]
    x,y=ref.x,ref.y
    if not np.array_equal(ev["x"],x) or not np.array_equal(ev["y"],y):
        raise ValueError("Reference changed")
    active=ref.positive&~after.tp
    original=active.copy()
    reasons=[("ineligible",~ref.eligible),("same_root",groups[x]==groups[y]),
         ("reconciliation",can[x]==can[y]),("shattered",pre[x]==pre[y]),
         ("taxon_overlap",np.any(masks[groups[x]]&masks[groups[y]],axis=1)),
         ("disjoint_direct",ev["significant"]),("disjoint_profile",ev["profile_hit"]),
         ("disjoint_uncalled",ev["would_pass"]),("disjoint_weak",ref.positive)]
    for label,select in reasons:
        use=active&select
        yield dict(endpoint=ref.name,scope=label,n=int(use.sum()),retained_error=int((use&~old.tp).sum()),
              new_error=int((use&old.tp).sum()),n_total=int(original.sum()),
              reciprocals=int((use&ev["reciprocal"]).sum()),profiles=int((use&ev["profile_hit"]).sum()),
              direct=int((use&ev["significant"]).sum()),potential=int((use&ev["would_pass"]).sum()))
        active&=~select
    if np.any(active):
        raise ValueError("Unaccounted losses")


def reconstruct(d,mode,control,label,source):
    pre,seq,can,phy,old=control
    base=phy if mode=="phy" else seq
    amount,method,island,tree=label.split(":")
    data=cache(d,source,mode+amount)
    lengths=np.load(REC/f"results/R003-{d.name}/trace.npz")["lengths"]
    direct,changed=next(m for name,m in joins(base,d.sp,data,lengths,mode) if name==method)
    copies,affected=next(m for name,m in patches(d,mode,pre,seq,can,base) if name==island)
    changed=changed|(base!=direct)
    if (changed&affected).any():
        raise ValueError("Overlapping interventions")
    final=np.where(affected,copies,direct)
    if mode=="phy":
        previous=root(d,can,phy,tree)
        added=extra_pairs(d.n,phy,final,d.sp,np.flatnonzero(changed|affected))
        keys=np.sort(np.r_[previous,added])
        if (np.diff(keys)<=0).any() or (final[keys//d.n]!=final[keys%d.n]).any():
            raise ValueError("Native consistency")
    else:
        keys=np.empty(0,np.int64)
    return dict(groups=final,keys=keys,changed=changed,islands=affected)


def run(d,dest,clock,config,source,builder=reconstruct):
    with timed(clock,"load"):
        control=controls(d)
    records=[]
    intervals=[]
    errors=[]
    for mode,(run,label) in zip(("seq","phy"),CHECKPOINTS[config]):
        with timed(clock,mode):
            data=builder(d,mode,control,label,source)
            np.savez(dest/(mode+".npz"),**data)
            target={r["endpoint"]:r for r in rows(HERE/(run+"_scores.tsv"))
                    if r["mode"]==mode and r["experiment"]==label}
            g=data["groups"]
            k=data["keys"]
            stats=group_stats(g,d.sp)
            for r,old in zip(d.refs,control[-1][mode]):
                after=Outcome(r,pairs=k) if r.qfo and mode=="phy" else Outcome(r,groups=g)
                native=len(k) if mode=="phy" else stats["cross_pairs"]
                record=dict(experiment=config,mode=mode,endpoint=r.name,**after.summary,**stats,
                         native=native,**after.change(old),**fragmentation(r,g))
                for field,value in record.items():
                    if field in target[r.name] and value is not None and field not in ("experiment","mode","endpoint"):
                        if float(target[r.name][field])!=value:
                            raise ValueError((r.name,field,target[r.name][field],value))
                records.append(record)
                q=paired(r,old,after)
                if q is not None:
                    for i,field in enumerate(("precision","recall","f1")):
                        intervals.append(dict(experiment=config,mode=mode,endpoint=r.name,quantity=field,
                              change=record["delta_"+field],low=q[0][i],high=q[1][i]))
                if mode=="phy":
                    errors.extend(attribute(d,r,old,after,g,control[0],control[2]))
    table(dest/"scores.tsv",records)
    table(dest/"intervals.tsv",intervals)
    table(dest/"remaining.tsv",errors)
    write(dest/"verified.json",dict(dataset=d.name,job=os.environ["SLURM_JOB_ID"],clock=clock,
           code=digest(__file__),builder=digest(builder.__code__.co_filename),config=config,source=source,
           files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("dataset")
    p.add_argument("run")
    p.add_argument("--config",default="R069-stable")
    p.add_argument("--source",default="R055")
    args=p.parse_args()
    dest=REC/f"results/{args.run}"
    dest.mkdir(parents=True)
    clock={}
    with timed(clock,"data"):
        d=Dataset(args.dataset)
    run(d,dest,clock,args.config,args.source)
