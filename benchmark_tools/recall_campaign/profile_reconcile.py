"""R243. Accept reconciled cross-source contacts only with explicit prior support."""
import os
import sys
import time

import numpy as np

from profile_context import ARMS,driver
from flow_score import corroborate,rec
from screen_placement import size_stats
from screen_combine import cache
from screen_inparalogs import addition
from screen_islands import controls
from reference import Dataset,contains
from scores import Outcome,group_stats,fragmentation
from common import REC,digest,write,timed
from report import table


def check(g,old,arm):
    n=len(g)
    f=arm["family"]
    root=arm["roots"]
    fields=arm["keys"]
    covered=f>=0
    chosen=np.flatnonzero(covered)
    mapping=np.full(n,-1,np.int64)
    mapping[g[chosen]]=f[chosen]
    if np.any(mapping[g]!=f):
        raise ValueError("Candidate lost part of a source")
    if (np.any(f[root]!=f) or np.any(root[root]!=root) or
          np.any(f[fields//n]<0) or np.any(root[fields//n]!=root[fields%n])):
        raise ValueError("Invalid root map")
    split=np.full(n,-1,np.int64)
    split[g[chosen]]=root[chosen]
    changed=covered&(split[g]!=root)
    size=int(f.max(initial=-1))+1
    def blocks(ids):
        return np.bincount(f[ids],minlength=size)>0
    prior=old[covered[old//n]]
    lost=prior[~contains(fields,prior)]
    short=blocks(lost//n)
    diff=blocks(changed)
    x,y=np.divmod(fields,n)
    cross=g[x]!=g[y]
    extra=blocks(x[~cross&~contains(old,fields)])
    live=blocks(x[cross])
    if (contains(old,fields[cross]).any() or
            np.any(f[prior//n]!=f[prior%n]) or
            np.any(f[lost//n]<0)):
        raise ValueError("Prior crosses families")
    return dict(missing=short,divided=diff,expanded=extra,live=live,cross=cross)


def details(g,prior,arm,meta,full_keys,leaders,sp):
    chk=check(g,prior,arm)
    f=arm["family"]
    n=len(g)
    has=f>=0
    total=len(chk["live"])
    # Every proposal corresponds to exactly two prior group IDs.
    lo=np.full(total,n,np.int64)
    hi=np.full(total,-1,np.int64)
    np.minimum.at(lo,f[has],g[has])
    np.maximum.at(hi,f[has],g[has])
    use=np.flatnonzero(hi>=0)
    if np.any(hi[use]<=lo[use]) or np.any((lo[f[has]]!=g[has])&(hi[f[has]]!=g[has])):
        raise ValueError("Not a pair of old roots")
    pairs=lo[use]*n+hi[use]
    j=np.searchsorted(meta["key"],pairs)
    if not np.array_equal(meta["key"][j],pairs):
        raise ValueError("Missing profile evidence")
    meta_fields={}
    for name,rule in (("replicated",contains(full_keys,pairs)),
        ("long",meta["coverage"][j]>=.5),
        ("profile",meta["raw"][j]-meta["reverse"][j]>=20)):
        allow=np.zeros(total,bool)
        allow[use]=rule
        meta_fields[name]=allow
    calls=chk["cross"]
    keys=arm["keys"][calls]
    vote=corroborate(sp,leaders,keys)
    edges=f[keys//n]
    witness=np.bincount(edges[vote.min(axis=1)>0],minlength=total)>0
    chk.update(**meta_fields,witness=witness,evidence=vote.max(axis=1)>0,keys=keys,edge=edges,
               tree=arm["tree"][calls],high=arm["high"][calls],touched=use)
    return chk


def profiles(z):
    valid=z["live"]&~z["missing"]
    intact=valid&~z["divided"]
    for mode,base in (("intact",intact),("unchanged",intact&~z["expanded"]),("repartition",valid)):
        for tag,keep,mask in (("all",base,None),("leader",base,z["evidence"]),
                ("witness",z["witness"],None),("long",z["long"],None),
                ("confident",base,z["high"]),("tree_only",base,z["tree"]),
                ("replicated",z["replicated"]&z["profile"],None),
                ("supported",z["witness"]&z["long"],z["high"]|z["evidence"])):
            accept=(base&keep)[z["edge"]]
            if mask is not None:
                accept&=mask
            # Every accepted block must retain at least one explicit cross-source proposal.
            active=np.bincount(z["edge"][accept],minlength=len(valid))>0
            yield mode+"_"+tag,active,z["keys"][accept]


def substitute(canonical,arm,active):
    selected=arm["family"]>=0
    chosen=np.flatnonzero(selected)
    use=chosen[active[arm["family"][chosen]]]
    new=canonical.copy()
    new[use]=arm["roots"][use]
    if not np.array_equal(new[new],new):
        raise ValueError("References a different source outside the replacement")
    return new


def repeated(meta):
    # Corroboration by proposal scores, not necessarily two independent trees.
    from profile_context import SCOPES,CHANNELS,choices
    count=np.zeros(len(meta["key"]),np.int8)
    for scope in SCOPES:
        rules=dict(choices(meta,scope))
        for k in CHANNELS:
            count+=rules[k+"_reciprocal"]
    return meta["key"][count>=2]


def run(d,dest):
    driver.validate()
    dest.mkdir()
    clock={}
    with timed(clock,"inputs"):
        before=controls(d)[-1]["phy"]
        src=cache(d,"R135","phy")
        g,old=src["groups"],src["keys"]
        stats=group_stats(g,d.sp)
        base=[Outcome(r,pairs=old) if r.qfo else Outcome(r,groups=g) for r in d.refs]
        meta=cache(d,"R230","features")
        prior=cache(d,"R201","prior")
        leaders=rec.Leaders(*(prior[k] for k in ("offset","target","score","runner")))
        full_keys=repeated(meta)
        point=np.full(len(g),len(g),np.int32)
        np.minimum.at(point,g,np.arange(len(g),dtype=np.int32))
        canonical=point[g]
    reports=[]
    results=[]
    for arm in ARMS:
        with timed(clock,arm):
            a=cache(d,"R242",arm)
            z=details(g,old,a,meta,full_keys,leaders,d.sp)
            reports.append(dict(arm=arm,blocks=len(z["touched"]),cross_calls=len(z["keys"]),
                   **{k:int(z[k].sum()) for k in ("live","missing","divided","expanded","witness","replicated")},
                   live_valid=int((z["live"]&~z["missing"]).sum())))
            for tag,approved,extra in profiles(z):
                t=time.monotonic(),time.process_time()
                new=substitute(canonical,a,approved)
                cost=dict(wall_s=time.monotonic()-t[0],cpu_s=time.process_time()-t[1])
                # Once verified: a prior call must also be present in this tree,
                # and all its endpoints must share that inferred root (check()).
                if np.any(approved&z["missing"]) or np.any(new[extra//d.n]!=new[extra%d.n]):
                    raise ValueError("Unprotected old or new pair")
                current=group_stats(new,d.sp)
                change=size_stats(g,new,current,stats)
                if not tag.startswith("repartition") and change["lost_memberships"]!=0:
                    raise ValueError("Severed intact membership")
                for r,control,previous in zip(d.refs,before,base):
                    trial=addition(r,previous,extra) if r.qfo else Outcome(r,groups=new)
                    results.append(dict(experiment=arm+"_"+tag,mode="phy",endpoint=r.name,
                         **trial.summary,**trial.change(control),**current,**change,**fragmentation(r,new),
                         **{"vs_selected_"+k:v for k,v in trial.change(previous).items()},
                         native=len(old)+len(extra),extra=len(extra),blocks=int(approved.sum()),**cost))
    table(dest/"scores.tsv",results)
    table(dest/"consistency.tsv",reports)
    write(dest/"verified.json",dict(dataset=d.name,clock=clock,job=os.environ["SLURM_JOB_ID"],
        code=digest(__file__),source=digest(REC/f"results/R242-{d.name}/verified.json"),
        files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(Dataset(sys.argv[1]),REC/"results"/sys.argv[2])
