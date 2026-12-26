"""R305. Distinguish replicated coverage from conflicting hits in external families."""
from collections import Counter
import os
import sys

import numpy as np
from numba import njit

from copy_diagnosis import trial,contains,source,rows
from common import REC,WORKING,digest,read,timed,write
from report import table
from stress_cli import validate

CHANNELS = {"H":"family_leader","D":"family_direct","U":"family_both"}


def directed(g,selected,queries,targets,both,chunk=1<<21):
    n = len(g)
    values = []
    for i in range(0,len(queries),chunk):
        a,b = g[queries[i:i+chunk]],g[targets[i:i+chunk]]
        external = a!=b
        for x,y in ((a,b),(b,a)) if both else ((a,b),):
            use = selected[x]&external
            values.append(np.unique(x[use].astype(np.int64)*n+y[use]))
    return np.unique(np.concatenate(values)) if values else np.empty(0,np.int64)


@njit(cache=True)
def flags(sp,g,keys,offset,neighbors,masks):
    # Two alternative families suffice only if none spans both taxa.
    out = np.zeros(len(keys),np.int8)
    for i,key in enumerate(keys):
        x,y = key//len(g),key%len(g)
        a,b = sp[x],sp[y]
        u,v = np.uint64(1)<<np.uint64(a%64),np.uint64(1)<<np.uint64(b%64)
        for j in range(offset[g[x]],offset[g[x]+1]):
            other = neighbors[j]
            first = (masks[other,a//64]&u)!=0
            second = (masks[other,b//64]&v)!=0
            if first and second:
                out[i] = 4
                break
            if first:
                out[i] |= 1
            if second:
                out[i] |= 2
    return out


def diagnose(sp,primary,g,keys,h,hits):
    n = len(g)
    if (np.any(g>=n) or np.any(g<0) or np.any(np.diff(keys)<=0)):
        raise ValueError("Invalid group or orientation")
    x,y = np.divmod(keys,n)
    if np.any(x>=y) or np.any(sp[x]==sp[y]) or np.any(g[x]!=g[y]) or np.any(primary[x]==primary[y]):
        raise ValueError("Not a disjoint new pair")
    owner = np.empty(len(np.bincount(primary)),g.dtype)
    owner[primary] = g
    if np.any(owner[primary]!=g):
        raise ValueError("Source was split")
    selected = np.bincount(g[x],minlength=n)>0
    _,_,masks = trial.rec.composition(g,sp)
    q = np.repeat(np.arange(n,dtype=np.int32),np.diff(h.offsets))
    leader = directed(g,selected,q,h.target,False)
    direct = directed(g,selected,hits[0],hits[1],True)
    edges = dict(H=leader,D=direct,U=np.union1d(leader,direct))
    stats = {}
    for label,values in edges.items():
        src,dst = np.divmod(values,n)
        off = np.r_[0,np.cumsum(np.bincount(src,minlength=n))]
        stats[label] = flags(sp,g,keys,off,dst,masks)
    return stats,edges


def choices(g,keys,island,stats):
    root = g[keys//len(g)]
    total = np.bincount(root,minlength=len(g))
    simple = np.bincount(g[island],minlength=len(g))
    if np.any((simple>0)&(simple!=np.bincount(g,minlength=len(g)))):
        raise ValueError("Partial island")
    for channel,values in stats.items():
        count = np.bincount(root[values==3],minlength=len(g))
        for domain,enabled in (("complement",simple==0),("all",total>0)):
            for policy,veto in (("any",count>0),("half",2*count>=total),("full",count==total)):
                active = (total>0)&enabled&veto
                yield channel+"_"+domain+"_"+policy,active,keys[active[root]]


def project(primary,g,active):
    # New labels live in a separate range from all unchanged labels.
    return np.where(active[g],primary.astype(np.int64)+len(g),g).astype(np.int32)


def one(base,row,stage,observed):
    pre,arms,sp,lengths,h,truth = trial.simulated(row,stage,base)
    if "phy" not in arms:
        return []
    name = f"{row['condition']}_{row['seed']}"
    ck = base/name/"seq/out"/WORKING/"high_sensitivity_checkpoint"
    hits = tuple(np.load(ck/("hit_"+k+".npy")) for k in ("queries","targets"))
    primary,can,_,rooted = arms["phy"]
    g,island = trial.rec.RecoveryPlan.prepare(sp,pre,can,lengths,h,phylogenetic=True).recover(primary)
    keys = np.sort(trial.extra_pairs(len(g),primary,g,sp,np.arange(len(g))))
    native = np.sort(np.r_[rooted,keys])
    stats,_ = diagnose(sp,primary,g,keys,h,hits)
    known = contains(truth,keys)
    for channel,values in stats.items():
        for kind in (True,False):
            observed[row["condition"],kind,CHANNELS[channel]] += int(np.sum((known==kind)&(values==3)))
    reference = trial.summary(native,truth)
    out = []
    for tag,active,drop in choices(g,keys,island,stats):
        pred = project(primary,g,active)
        calls = native[~contains(drop,native)]
        expected = trial.extra_pairs(len(g),primary,pred,sp,np.arange(len(g)))
        if not np.array_equal(calls,np.sort(np.r_[rooted,expected])):
            raise ValueError("Unexpected closure")
        score = trial.summary(calls,truth)
        out.append(dict(stage=stage,case=name,seed=row["seed"],condition=row["condition"],
               experiment=tag,**score,**{"d_"+k:v-reference[k] for k,v in score.items()},
               vetoed=int(active.sum()),removed=len(drop)))
    return out


def run(dest):
    validate()
    base = REC/"results/R301-exposed"
    source(base)
    expected = Counter({(r["condition"],r["ortholog"]=="True",r["evidence"]):
        int(r["both_nominated"])-int(r["shared_group"]) for r in rows(base/"summary.tsv")
        if r["evidence"] in CHANNELS.values()})
    dest.mkdir()
    results,observed,clock = [],Counter(),{}
    for stage,folder,row in trial.sim_cases():
        with timed(clock,f"{stage}_{row['condition']}_{row['seed']}"):
            results.extend(one(folder,row,stage,observed))
    if len(clock)!=105 or len(results)!=98*18 or +observed!=+expected:
        raise ValueError(("Inconsistent exposures",len(results),observed-expected,expected-observed))
    summary = []
    for tag in sorted({r["experiment"] for r in results}):
        for condition in ("all",*sorted({r["condition"] for r in results})):
            data = [r for r in results if r["experiment"]==tag and condition in ("all",r["condition"])]
            summary.append(dict(experiment=tag,condition=condition,cases=len(data),
                   active=sum(r["vetoed"]>0 for r in data),vetoed=sum(r["vetoed"] for r in data),
                   lost_tp=-sum(r["d_tp"] for r in data),removed_fp=-sum(r["d_fp"] for r in data),
                   **{"d_"+k:float(np.mean([r["d_"+k] for r in data])) for k in ("precision","recall","f1")}))
    table(dest/"scores.tsv",results)
    table(dest/"summary.tsv",summary)
    write(dest/"verified.json",dict(dataset="exposed",job=os.environ["SLURM_JOB_ID"],source=digest(__file__),
            clock=clock,prior=digest(base/"verified.json"),files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1])
