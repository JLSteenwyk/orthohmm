"""R606. Independent reach and substitution costs of unrestricted single-copy lineages."""
import os
import sys

import numpy as np
from common import REC, digest, timed, read, write
from report import table
from scores import Outcome
import global_hierarchy as gh
from stages import checked


def match(keys,full):
    if not len(full):
        return np.zeros(len(keys),bool),np.zeros(len(keys),np.int64)
    pos = np.minimum(len(full)-1,np.searchsorted(full,keys))
    return keys==full[pos],pos


def direct(ds,n,t):
    folder,_ = gh.rc.prior("R053",ds)
    with np.load(folder/"novel.npz") as f:
        targeted = np.sort(f["x"].astype(np.int64)*n+f["y"])
    _,_ = gh.rc.prior("R597",ds)
    hits,_ = gh.rg.replay.extra(ds,n,"full",novel=True)
    relay = hits[0].astype(np.int64)*n+hits[1]
    k = t["x"].astype(np.int64)*n+t["y"]
    full = t["found"]>0
    result = {}
    for channel,search in (("standard",targeted),("relay",relay)):
        full = full|gh.ti.contains(search,k)
        a,b = np.split(full,2)
        result[channel] = (a|b,a&b)
    return result


def proposals(ds,stamps):
    for name,channel in (("R605a","standard"),("R605b","relay")):
        folder,stamps[name] = gh.rc.prior(name,ds)
        info = read(folder/"verified.json")
        if (info["code"]!=digest(gh.__file__) or info["sparse"]!=digest(gh.sh.__file__) or
                info["channel"]!=channel):
            raise ValueError("Unverified sparse archive")
        for method in gh.hv.dense.MODES:
            with np.load(folder/(method+".npz")) as f:
                yield channel,method,dict(f)


def measure(d,r,base,prior,can,keys,ix,model,active):
    h = model["lineage"]
    assigned = Outcome(r,pairs=keys) if r.qfo else Outcome(r,groups=h)
    mask,idx = match(r.keys,keys)
    included = h[r.x]==h[r.y]
    if not np.array_equal(included,mask):
        raise ValueError("Different output for sparse membership and closure")
    gained = assigned.tp&~base.tp
    outside = can[r.x]!=can[r.y]
    blocked = prior["groups"][r.x]!=prior["groups"][r.y]
    if np.any(gained&~r.eligible):
        raise ValueError("Not eligible")
    direct_,mutual = active
    gap = model["gap"][ix[idx]]
    floor = model["floor"][ix[idx]]
    cost = dict(outside=int((gained&outside).sum()),different_group=int((gained&blocked).sum()),
               without_direct=int((gained&~direct_).sum()),two_directions=int((gained&mutual).sum()),
               margin=int((gained&(gap>=.1)).sum()),whole_path=int((gained&(floor>=.1)).sum()))
    return dict(**assigned.summary,**assigned.change(base),**cost,**gh.ti.ceiling(r,base,included))


def run(ds,dest):
    gh.ti.validate()
    clock,stamps,results = {},{},[]
    dest.mkdir()
    with timed(clock,"inputs"):
        d,c = gh.ti.Dataset(ds),gh.rg.prior.Input(ds)
        if d.ids!=c.ids or not np.array_equal(d.sp,c.sp):
            raise ValueError("Different input order")
        prior = gh.ti.cache(d,"R135","phy")
        old = gh.rg.prior.pi.evaluation(d,"phy",prior["groups"],prior)
        trace = checked(REC/f"results/R003-{ds}","trace.npz","trace")
        full = direct(ds,d.n,trace)
        n = len(trace["x"])//2
        universe = trace["x"][:n].astype(np.int64)*d.n+trace["y"][:n]
        selected = []
        for r in d.refs:
            hit,ids = match(r.keys,universe)
            if not hit.all():
                raise ValueError("Missing keys")
            selected.append(ids)
    with timed(clock,"scores"):
        for channel,method,model in proposals(ds,stamps):
            keys,ix = gh.sh.pairs(model)
            for r,base,ids in zip(d.refs,old,selected,strict=True):
                active = [v[ids] for v in full[channel]]
                out = measure(d,r,base,prior,c.can,keys,ix,model,active)
                results.append(dict(channel=channel,method=method,endpoint=r.name,**out))
    table(dest/"capacity.tsv",results)
    write(dest/"verified.json",dict(dataset=ds,clock=clock,job=os.environ["SLURM_JOB_ID"],
          code=digest(__file__),parents=stamps,files={"capacity.tsv":digest(dest/"capacity.tsv")}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
