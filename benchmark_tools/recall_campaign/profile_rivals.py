"""R282. Competing HMM profiles for the *same target taxon* veto proposed calls."""
import os
import sys
import time

import numpy as np
from numba import njit

from common import REC,digest,timed,write
from flow_score import corroborate,rec
from flow_compatibility import merge
from joint_witness import verify
from profile_reconcile import check
from reference import Dataset
from report import table
from screen_combine import cache
from screen_islands import controls
from screen_outgroup import score
from stress_cli import validate


@njit(cache=True)
def ranked(x,y,weights,offset,taxa,width):
    # One slot per nominated query and target species. Keep ties as zero margins.
    top = np.zeros((len(offset)-1,width))
    second = np.zeros_like(top)
    owner = np.full(top.shape,-1,np.int32)
    for k in range(len(weights)):
        val = weights[k]
        for a,b in ((x[k],y[k]),(y[k],x[k])):
            for j in range(offset[b],offset[b+1]):
                t = taxa[j]
                if val>top[a,t]:
                    second[a,t] = top[a,t]
                    top[a,t] = val
                    owner[a,t] = b
                elif val>second[a,t]:
                    second[a,t] = val
    return top,second,owner


def occurrences(g,sp,x,y):
    ng = int(g.max())+1
    width = int(sp.max())+1
    index = np.full(ng,-1,np.int32)
    roots = np.unique(np.r_[x,y])
    index[roots] = np.arange(len(roots))
    profile = index[g]
    valid = profile>=0
    keys = np.unique(profile[valid].astype(np.int64)*width+sp[valid])
    which,taxa = np.divmod(keys,width)
    offset = np.r_[0,np.cumsum(np.bincount(which,minlength=len(roots)))]
    if np.any(np.diff(offset)==0):
        raise ValueError("Empty family")
    return index,offset,taxa,width


def margins(g,sp,meta,look,channel,keys):
    idx,offset,taxa,width = look
    value = meta[channel+"_normalized"]
    a,b = idx[meta["x"]],idx[meta["y"]]
    if np.any(a<0) or np.any(b<0) or np.any(~np.isfinite(value)) or np.any(value<0):
        raise ValueError("Invalid profile comparisons")
    top,second,owner = ranked(a,b,value,offset,taxa,width)
    x,y = np.divmod(keys,len(g))
    left,right = np.minimum(g[x],g[y]).astype(np.int64),np.maximum(g[x],g[y])
    group = left*len(g)+right
    row = np.searchsorted(meta["key"],group)
    if np.any(row>=len(value)) or np.any(meta["key"][row]!=group) or np.any(value[row]<=0):
        raise ValueError("Missing parent profile")
    def gap(s,t):
        i = idx[g[s]],sp[t]
        other = np.where(owner[i]==idx[g[t]],second[i],top[i])
        return 1-other/value[row]
    out = np.minimum(gap(x,y),gap(y,x))
    global_gap = meta["all_"+channel][row]
    if np.any((global_gap>=0)&(out+1.e-12<global_gap)):
        raise ValueError("Taxon subset more stringent than all competitors")
    return row,out


def accept(edges,gap,valid,margin,whole):
    ok = gap>0 if margin==0 else gap>=margin
    if whole:
        failed = np.bincount(edges[~ok],minlength=len(valid))
        return (valid&(failed==0))[edges]
    return valid[edges]&ok


def evaluate(g,sp,prior,h,arm,meta,look,channel,counts):
    z = check(g,prior,arm)
    valid = z["live"]&~z["missing"]&~z["divided"]
    keys = arm["keys"][z["cross"]]
    edges = arm["family"][keys//len(g)]
    row,gap = margins(g,sp,meta,look,channel,keys)
    cover = meta["seq_coverage" if channel=="seq" else "coverage"][row]
    short = np.zeros(len(valid),bool)
    short[edges[cover<.5]] = True
    mutual = (corroborate(sp,h,keys)>0).all(axis=1)
    twice = np.bincount(edges[mutual],minlength=len(valid))>=2
    if np.any(meta["overlap"][row]) or np.any(edges<0):
        raise ValueError("Not an intact disjoint context")
    counts.append(dict(channel=channel,proposed=len(keys),eligible=int(valid[edges].sum()),
        clear=int(np.sum((gap>0)&valid[edges])),tied=int(np.sum((gap==0)&valid[edges])),
        conflict=int(np.sum((gap<0)&valid[edges]))))
    yield channel+"_unfiltered",keys[valid[edges]]
    for name,rule in (("any",valid),("half",valid&~short),("multiple",valid&twice)):
        for threshold in (0,.10,.20):
            for level in ("group","pair"):
                flag = accept(edges,gap,rule,threshold,level=="group")
                yield f"{channel}_{name}_{level}_{threshold}",keys[flag]


def projections(d,src,counts,clock):
    m = cache(d,"R230","features")
    g = src["groups"]
    prior = cache(d,"R201","prior")
    h = rec.Leaders(*(prior[k] for k in ("offset","target","score","runner")))
    look = occurrences(g,d.sp,m["x"],m["y"])
    for channel in ("raw","excess","seq"):
        with timed(clock,channel):
            a = cache(d,"R242","disjoint_"+channel)
            options = list(evaluate(g,d.sp,src["keys"],h,a,m,look,channel,counts))
        for name,keys in options:
            start = time.monotonic(),time.process_time()
            prediction,take,joins = merge(g,keys)
            if not take.all():
                raise ValueError("Multiple assignments")
            yield name,prediction,keys,joins,dict(wall_s=time.monotonic()-start[0],
                                                 cpu_s=time.process_time()-start[1])


def run(d,dest):
    validate()
    dest.mkdir()
    counts,clock = [],{}
    with timed(clock,"inputs"):
        src = cache(d,"R135","phy")
        old = controls(d)[-1]["phy"]
    with timed(clock,"screen"):
        score(d,dest,src,old,projections(d,src,counts,clock))
        table(dest/"counts.tsv",counts)
        verify(d,dest,{k+"_unfiltered":("R243","disjoint_"+k+"_intact_all") for k in ("raw","excess","seq")})
    write(dest/"verified.json",dict(job=os.environ["SLURM_JOB_ID"],dataset=d.name,clock=clock,
         source=digest(__file__),files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(Dataset(sys.argv[1]),REC/"results"/sys.argv[2])
