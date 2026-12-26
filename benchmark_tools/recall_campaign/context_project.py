"""R554. Add complete, independently certified native extensions, not pair filters."""
import os
import sys
import time

import numpy as np

import context_components as cc
from common import REC, read, digest, timed, write
from context_score import hit_count
from join_support import components
from reference import Dataset
from report import table
from scores import Outcome, fragmentation, group_stats
from screen_combine import cache
from screen_inparalogs import addition
from screen_islands import controls


def partitions(x,y,n):
    """Component of new calls after contracting each indivisible input unit."""
    if len(x) != len(y) or np.any(x<0) or np.any(y<0) or np.any(x>=n) or np.any(y>=n):
        raise ValueError("Incorrect unit IDs")
    groups = components(n,x,y,np.ones(len(x),bool))
    if np.any(groups[x]!=groups[y]):
        raise ValueError("Partial extension")
    return groups[x]


def supported(x,y,block,n,votes,every):
    """Reject unsupported units or contacts, always rejecting the entire extension."""
    if len(votes) != len(x) or votes.dtype != bool:
        raise ValueError("Expected a boolean mask for each new pair")
    if every:
        bad = ~votes
    else:
        good = np.zeros(n,bool)
        good[x[votes]] = good[y[votes]] = True
        bad = ~(good[x] & good[y])
    veto = np.zeros(n,bool)
    veto[block[bad]] = True
    return ~veto[block]


def policy(x,y,n,confidence,hit):
    block = partitions(x,y,n)
    yield "all",block,np.ones(len(x),bool)
    for name,votes in (("high",confidence),("one",hit>=1),("both",hit==2),
                       ("high_one",confidence & (hit>=1)),("high_both",confidence & (hit==2))):
        for scope,all_links in [("unit",False),("edge",True)]:
            yield name+"_"+scope,block,supported(x,y,block,n,votes,all_links)


def proposals(g,atom,regime,extra,high,hits,masks):
    a,b = np.divmod(extra,len(g))
    for tag,u in (("source",g),("atom",atom)):
        for requirement in ("retains","identical"):
            start,cpu = time.monotonic(),time.process_time()
            keep = masks[tag+"_"+requirement]
            active = keep[a] & keep[b]
            x,y = u[a[active]],u[b[active]]
            bucket = regime[a[active]]
            keys = extra[active]
            if not np.array_equal(bucket,regime[b[active]]):
                raise ValueError("An extension crosses strata")
            links = policy(x,y,len(g),high[active],hits[active])
            for evidence,block,mask in links:
                for name,band in (("combined",0),("small",1),("large",2)):
                    take = mask if not band else mask & (bucket==band)
                    added = keys[take]
                    new,merges = cc.grow(g,added)
                    affected = len(np.unique(block[take]))
                    code = ".".join((tag,requirement,name,evidence))
                    attrs = dict(extensions=affected,joins=merges,
                                 selection_wall_s=time.monotonic()-start,
                                 selection_cpu_s=time.process_time()-cpu)
                    yield code,new,added,attrs
                    start,cpu = time.monotonic(),time.process_time()


def run(ds,dest):
    dest.mkdir()
    clock = {}
    with timed(clock,"inputs"):
        folder = REC/f"results/R553-{ds}"
        receipt = read(folder/"verified.json")
        if (receipt["code"]!=digest(cc.__file__) or receipt["dataset"]!=ds or
                any(digest(folder/k)!=v for k,v in receipt["files"].items())):
            raise ValueError("Unverified precheck")
        d = Dataset(ds)
        old,unit,roots,regime,extra,high,masks,ref,alt = cc.features(d)
        if receipt["source"]!=ref or receipt["alternative"]!=len(alt):
            raise ValueError("Stale alternative")
        g = old["groups"]
        x,y = np.divmod(extra,d.n)
        hits = hit_count(x,y,cache(d,"R201","prior"),d.n)
        base = [Outcome(r,pairs=old["keys"]) if r.qfo else Outcome(r,groups=g) for r in d.refs]
        control = controls(d)[-1]["phy"]
    with timed(clock,"projections"):
        out = []
        for code,new,add,attrs in proposals(g,unit,regime,extra,high,hits,masks):
            a,b = np.divmod(add,d.n)
            if np.any(new[a]!=new[b]) or not cc.stable(new,g).all():
                raise ValueError("Incorrect projection onto old groups")
            stats = group_stats(new,d.sp)
            for r,before,previous in zip(d.refs,base,control):
                after = addition(r,before,add) if r.qfo else Outcome(r,groups=new)
                changes = after.change(before)
                if changes["lost_tp"] or changes["removed_fp"]:
                    raise ValueError("Lost a prior call")
                out.append(dict(experiment=code,mode="phy",endpoint=r.name,**after.summary,
                         **after.change(previous),**stats,**fragmentation(r,new),
                         native=len(old["keys"])+len(add),extra_pairs=len(add),**attrs,
                         **{"vs_selected_"+k:v for k,v in changes.items()}))
            if len(out)//len(base) % 11==0:
                print(code,len(add),flush=True)
        table(dest/"scores.tsv",out)
    write(dest/"verified.json",dict(dataset=ds,job=os.environ["SLURM_JOB_ID"],clock=clock,
          code=digest(__file__),source=digest(folder/"verified.json"),
          leaders=digest(REC/f"results/R201-{ds}/prior.npz"),
          files={"scores.tsv":digest(dest/"scores.tsv")}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
