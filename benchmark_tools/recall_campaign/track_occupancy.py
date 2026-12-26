"""R376. Detectability of a second, distinct HMM match next to a native partner."""
from collections import Counter,defaultdict
import os
import sys

import numpy as np
import track_scores as job
from common import REC,digest,timed,write
from partial_review import source
from reference import contains,packed
from report import table

LIMITS = (1e-4,.01,.1,1.,10.,np.inf)


def index(keys,query):
    loc = np.searchsorted(keys,query)
    if np.any(loc>=len(keys)) or not np.array_equal(keys[loc],query):
        raise ValueError("Missing score")
    return loc


def leaders(z,n,sp,taxa,requests,channel):
    keys = z["keys"]
    q,t = np.divmod(keys,n)
    slot = q*taxa+sp[t]
    which = np.unique(requests)
    ok = contains(which,slot)
    if channel!="full":
        ok &= contains(z[channel],keys)
    sub = np.flatnonzero(ok)
    # Ties do not count as affirmative evidence.
    winner = np.full(len(which),-1,np.int64)
    if len(sub):
        rank = sub[np.lexsort((t[sub],-z["score"][sub],slot[sub]))]
        pos = np.flatnonzero(np.r_[True,np.diff(slot[rank])!=0])
        one = rank[pos]
        after = rank[np.minimum(pos+1,len(rank)-1)]
        unique = (pos+1==len(rank))|(slot[after]!=slot[one])|(z["score"][one]>z["score"][after])
        winner[index(which,slot[one[unique]])] = one[unique]
        if channel=="full":
            if len(pos)!=len(which) or not np.array_equal(np.diff(np.r_[pos,len(rank)]),
                                               np.bincount(sp)[which%taxa]):
                raise ValueError("Incomplete species")
    return winner[index(which,requests)]


def proposals(z,sp,channel):
    x,y,a = z["tr"]
    n,taxa = len(sp),int(sp.max())+1
    if not len(x):
        return (np.empty(0,np.int64),)*4+(np.empty(0,float),)
    pos = leaders(z,n,sp,taxa,y*taxa+sp[a],channel)
    anchor = index(z["keys"],y*n+a)
    ok = (pos>=0)&(z["score"][pos]>z["score"][anchor])
    b = z["keys"][pos]%n
    if np.any(b[ok]==a[ok]) or np.any(sp[b[ok]]!=sp[a[ok]]):
        raise ValueError("Wrong competitor")
    return x[ok],y[ok],a[ok],b[ok],z["evalue"][pos[ok]]


def truth_mask(links,truth,n):
    x,y,a,b = links[:4]
    return (contains(truth,packed(x,a,n))&~contains(truth,packed(y,a,n))&
            contains(truth,packed(y,b,n))&~contains(truth,packed(x,b,n)))


def evaluate(z,g,sp,extra,truth):
    n = len(g)
    correct = contains(truth,extra)
    for tag in ("full",*job.WIDTHS.values()):
        links = proposals(z,sp,tag)
        x,y,a,b,ev = links
        keys = packed(x,y,n)
        identity = truth_mask(links,truth,n)
        if np.any(contains(truth,keys[identity])):
            raise ValueError("Incompatible exclusive orthology")
        ix = index(extra,keys)
        for scope,take in (("any",a!=b),("other_group",g[b]!=g[a]),("internal",g[b]==g[a])):
            for limit in LIMITS:
                uses = take & ((ev<limit) if np.isfinite(limit) else True)
                hits = np.zeros(len(extra),bool)
                hits[ix[uses]] = True
                for good in (True,False):
                    use = (correct==good)
                    yield (tag,scope,str(limit),good),dict(total=use.sum(),flagged=(use&hits).sum(),
                           genuine=len(np.unique(keys[uses&identity])) if not good else 0)


def run(dest,label):
    srcs = [REC/f"results/{label}-p{i}" for i in (0,1)]
    locks = [source(f) for f in srcs]
    if any(r["code"]!=digest(job.__file__) or r["census"]!=digest(job.census.__file__) or
           r["worker"]!=job.ranking.provenance() for r in locks):
        raise ValueError("Evidence source changed")
    dest.mkdir()
    clock,aggregate = {},defaultdict(Counter)
    for i,(meta,root,g,_,sp,extra,native,target,_,_) in enumerate(job.census.panels()):
        key = f"{meta['stage']}_{meta['condition']}_{meta['seed']}"
        with timed(clock,key):
            d = dict(np.load(srcs[i%2]/(key+".npz")))
            new,prior,truth = (job.encode(p,len(g)) for p in (extra,native,target))
            if not np.array_equal(d["tr"],job.triads(new,prior,g,sp)):
                raise ValueError("Different native witnesses")
            for category,counts in evaluate(d,g,sp,new,truth):
                for site in ("all",meta["stage"]):
                    aggregate[(site,*category)].update(counts)
    out = []
    for (stage,ranking,scope,limit,good),ct in sorted(aggregate.items()):
        if stage=="all" and ct["total"]!=(18929 if good else 250):
            raise ValueError("Invalid denominator")
        out.append(dict(stage=stage,ranking=ranking,scope=scope,threshold=limit,correct=good,**ct))
    table(dest/"signals.tsv",out)
    write(dest/"verified.json",dict(dataset="exposed",source=digest(__file__),clock=clock,
         job=os.environ["SLURM_JOB_ID"],files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1],sys.argv[2])
