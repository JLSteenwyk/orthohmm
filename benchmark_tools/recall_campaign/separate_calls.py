"""R256: after an ancestral merge, predict only pairs with separate corroboration."""
import os
import sys
import time

import numpy as np

from flow_witness import witnesses,rec
from common import REC,HERE,digest,write,read,timed
from reference import Dataset,contains
from screen_combine import cache
from screen_islands import controls
from screen_outgroup import score
from panel import rows
from stress_cli import validate

ARMS = ("W0","WR","WT","WH","WP")


def masks(votes):
    direct,same,_,rep,_,different,counter,_,_ = votes.T
    mutual = direct==2
    supported = (direct>0)&(rep>0)&(same>different)&(counter==0)
    return {"W0":np.zeros(len(votes),bool),"WR":mutual,"WT":mutual&(rep>0)&(counter==0),
            "WH":mutual|supported,"WP":np.ones(len(votes),bool)}


def issue(g,sp,h,w,wp):
    if (np.any(np.diff(wp)<=0) or np.any(np.diff(w)<=0) or not contains(wp,w).all()):
        raise ValueError("Invalid priorities")
    p = wp[~contains(w,wp)]
    conditions = masks(witnesses(sp,g,h,p))
    for label in ARMS:
        out = np.sort(np.r_[w,p[conditions[label]]])
        if label=="WP" and not np.array_equal(out,wp):
            raise ValueError("Lost calls")
        yield label,out


def arms(current,g,sp,h):
    new,w,full = (current[k] for k in ("groups","W","WP"))
    joins = np.unique(g).size-np.unique(new).size
    start = time.monotonic(),time.process_time()
    for label,call in issue(g,sp,h,w,full):
        cost = dict(wall_s=time.monotonic()-start[0],cpu_s=time.process_time()-start[1],
                    native_W=len(w),native_P=len(call)-len(w),ancestral_P=len(full)-len(w))
        yield label,new,call,joins,cost


def parity(scores):
    prior = {(r["endpoint"],r["experiment"]):r for r in rows(HERE/"R245p_scores.tsv")}
    for r in scores:
        old = prior[r["endpoint"],"WP"]
        if any(r[key]!=old[key] for key in ("groups","singletons","cross_pairs")):
            raise ValueError("Membership changed")
        if r["endpoint"] not in ("OrthoBench","Three Kingdoms"):
            if r["experiment"]=="W0":
                old = prior[r["endpoint"],"W"]
            elif r["experiment"]!="WP":
                continue
        if any(r[key]!=old[key] for key in ("tp","fp","fn","precision","recall","f1")):
            raise ValueError("Contrast differs from parent")


def run(d,dest):
    validate()
    dest.mkdir()
    clock = {}
    with timed(clock,"load"):
        source = cache(d,"R135","phy")
        control = controls(d)[-1]["phy"]
        before = cache(d,"R201","prior")
        h = rec.Leaders(*(before[k] for k in ("offset","target","score","runner")))
        base = REC/f"results/R252-{d.name}"
        pairs = base/"wp.npz"
        if digest(pairs)!=read(base/"verified.json")["files"][pairs.name]:
            raise ValueError("Wrong projection")
        data = dict(np.load(pairs))
    with timed(clock,"score"):
        score(d,dest,source,control,arms(data,source["groups"],d.sp,h))
        parity(rows(dest/"scores.tsv"))
    write(dest/"verified.json",dict(dataset=d.name,job=os.environ["SLURM_JOB_ID"],clock=clock,
          code=digest(__file__),reference=digest(pairs),files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(Dataset(sys.argv[1]),REC/"results"/sys.argv[2])
