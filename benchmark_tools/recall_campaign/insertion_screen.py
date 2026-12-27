"""R593. Cross-component cograph attachments under fixed competing evidence."""
from itertools import product
import os
import sys
import time

import numpy as np
from numba import njit

import insertion_capacity as cap
from common import REC,digest,read,timed,write
from context_score import join
from report import table
from screen_islands import controls
from triplet_decisions import Verify

io,mc = cap.io,cap.mc
KINDS = ("unrestricted","one","every","reciprocal")


def order(data,n,support,protected,unique):
    a,b = data["host"],data["guest"]
    relevant = {"unrestricted":np.ones(len(a),bool),"one":data["highest"]>0,
                "every":data["lowest"]>0,"reciprocal":data["lowest"]==2}[support]
    if protected:
        relevant &= data["retains"]
    eligible = np.flatnonzero(relevant)
    # Resolve competing orientations by most tree-supported contacts, then ID.
    code = np.minimum(a,b).astype(np.int64)*n+np.maximum(a,b)
    idx = eligible[np.lexsort((a[eligible],-data["count"][eligible],code[eligible]))]
    idx = idx[np.unique(code[idx],return_index=True)[1]]
    if unique:
        degree = np.bincount(np.r_[a[idx],b[idx]],minlength=n)
        idx = idx[(degree[a[idx]]==1)&(degree[b[idx]]==1)]
    count = data["count"][idx]
    fraction = count/data["total"][idx]
    return idx[np.lexsort((b[idx],a[idx],-count,-fraction))]


@njit(cache=True)
def select(a,b,groups,ranked,limit):
    size = np.bincount(groups)
    parent = np.arange(len(size))
    used = np.zeros(len(groups),np.bool_)
    mask = np.zeros(len(a),np.bool_)
    for i in ranked:
        x,y = a[i],b[i]
        if used[x] or used[y]:
            continue
        p,q = groups[x],groups[y]
        while parent[p]!=p:
            p = parent[p]
        while parent[q]!=q:
            q = parent[q]
        if p!=q:
            if size[p]+size[q]>limit:
                continue
            if size[p]<size[q]:
                p,q = q,p
            size[p] += size[q]
            parent[q] = p
        elif size[p]>limit:
            continue
        used[x] = used[y] = mask[i] = True
    return mask


def evaluate(data,g,sp,prior,support,protected,unique):
    ranked = order(data,len(g),support,protected,unique)
    host,guest = data["host"],data["guest"]
    take = select(host,guest,g,ranked,250)
    new_edges = np.sort(data["keys"][np.repeat(take,data["count"])])
    x,y = host[take],guest[take]
    if len(np.unique(np.r_[x,y]))!=2*len(x):
        raise ValueError("Duplicate allocation")
    across = g[x]!=g[y]
    new,merges = join(g,g[x[across]],g[y[across]])
    if np.bincount(new).max()>max(250,np.bincount(g).max()) or not mc.cc.stable(new,g).all():
        raise ValueError("Inconsistent grouping")
    # Re-derive decomposition on full affected roots, not just atom pairs.
    safe = Verify(dict(groups=new,keys=prior),sp).check(new_edges)
    return new,new_edges,dict(atoms=2*len(x),offers=len(ranked),across=across.sum(),joins=merges,
             checked=safe,partial=int((data["count"][take]<data["total"][take]).sum()))


def run(ds,dest):
    ledger = {name:cap.roster(name) for name in ("ob","three","qfo")}
    if not cap.possible([item for data,_ in ledger.values() for item in data]):
        raise ValueError("Below ceiling")
    dest.mkdir()
    clock,report = {},[]
    with timed(clock,"inputs"):
        d = mc.Dataset(ds)
        old = mc.cache(d,"R135","phy")
        g,prior = old["groups"],old["keys"]
        base = [mc.Outcome(r,pairs=prior) if r.qfo else mc.Outcome(r,groups=g) for r in d.refs]
        control = controls(d)[-1]["phy"]
        maxima = {(r["channel"],r["endpoint"]):int(r["available"]) for r in ledger[ds][0] if r["kind"]=="all"}
    for name in io.CHANNELS:
        with timed(clock,name):
            data = mc.cache(d,"R591",name)
            for support,protected,unique in product(KINDS,(False,True),(True,False)):
                title = ".".join((name,support,"retained" if protected else "any",
                                  "unique" if unique else "greedy"))
                start,cpu = time.monotonic(),time.process_time()
                proposed,extra,info = evaluate(data,g,d.sp,prior,support,protected,unique)
                cost = dict(select_wall_s=time.monotonic()-start,select_cpu_s=time.process_time()-cpu)
                stats = mc.group_stats(proposed,d.sp)
                for r,before,orig in zip(d.refs,base,control,strict=True):
                    after = mc.addition(r,before,extra) if r.qfo else mc.Outcome(r,groups=proposed)
                    delta = after.change(before)
                    if delta["lost_tp"] or delta["removed_fp"] or delta["added_tp"]>maxima[name,r.name]:
                        raise ValueError("Outside preregistered bound")
                    report.append(dict(experiment=title,mode="phy",endpoint=r.name,**after.summary,
                            **after.change(orig),**mc.fragmentation(r,proposed),**info,**cost,**stats,
                            native=len(prior)+len(extra),extra_pairs=len(extra),
                            **{"vs_selected_"+k:v for k,v in delta.items()}))
    if len(report)!=80*len(d.refs):
        raise ValueError("Incomplete panel")
    table(dest/"scores.tsv",report)
    write(dest/"verified.json",dict(dataset=ds,clock=clock,job=os.environ["SLURM_JOB_ID"],
          code=digest(__file__),capacity={k:s for k,(_,s) in ledger.items()},
          files={"scores.tsv":digest(dest/"scores.tsv")}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
