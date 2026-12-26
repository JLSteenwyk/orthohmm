"""R299 and R300. Suppress ambiguous tree proposals using four-way HMM competition."""
import os
import sys
import time

import numpy as np
from numba import njit

import tail_capacity as screen
from common import HERE,REC,digest,read,timed,write
from flow_compatibility import compatible,merge,MODES
from flow_score import corroborate,rec
from panel import rows
from reference import Dataset
from report import table
from screen_combine import cache
from screen_islands import controls
from screen_outgroup import score


@njit(cache=True)
def member(keys,x,y,n):
    k = np.int64(min(x,y))*n+max(x,y)
    i = np.searchsorted(keys,k)
    return i<len(keys) and keys[i]==k


@njit(cache=True)
def close(sp,h,keys):
    """All implied corners in this same tree and mutual best representative copies."""
    n = len(sp)
    z = np.zeros((len(keys),4),np.bool_)
    for i,key in enumerate(keys):
        x,y = key//n,key%n
        a = rec._find(sp,h,x,sp[y])
        b = rec._find(sp,h,y,sp[x])
        if a<0 or b<0:
            continue
        u,v = h.target[b],h.target[a]
        if not (member(keys,u,y,n) and member(keys,x,v,n) and member(keys,u,v,n)):
            continue
        z[i,0] = True
        c = rec._find(sp,h,u,sp[y])
        d = rec._find(sp,h,v,sp[x])
        if c<0 or d<0 or h.target[c]!=v or h.target[d]!=u:
            continue
        z[i,1] = True
        z[i,2] = h.runner_up[c]<=.9*h.score[c] and h.runner_up[d]<=.9*h.score[d]
        p = rec._find(sp,h,x,sp[x])
        q = rec._find(sp,h,y,sp[y])
        first = x==u or (p>=0 and h.target[p]==u and h.score[p]>=h.score[a])
        second = y==v or (q>=0 and h.target[q]==v and h.score[q]>=h.score[b])
        z[i,3] = first and second
    return z


def features(g,native,sp,h,tree):
    loc,glob,detail = compatible(g,native,tree)
    keys = tree["keys"]
    margin = corroborate(sp,h,keys)
    direct = (margin>=0).any(axis=1)
    mutual = (margin>=0).all(axis=1)
    high = tree["high"]
    corners,anchor,clear,copy = close(sp,h,keys).T
    if np.any(mutual&~(anchor&copy)) or np.any(anchor&~corners):
        raise ValueError("Failure to retain mutual leaders")
    detail.update(four=int(corners.sum()),anchor=int(anchor.sum()),mutual=int(mutual.sum()),
                  local_gain=int((loc&anchor&~mutual).sum()),global_gain=int((glob&anchor&~mutual).sum()))
    variants = dict(all=np.ones(len(keys),bool),high=high,direct=direct,mutual=mutual,
                    clear=(margin>=.1).all(axis=1),four=corners,closed=anchor,
                    closed_direct=anchor&direct,closed_clear=clear,closed_high=anchor&high,
                    closed_copy=copy)
    return keys,dict(local=loc,global_ok=glob),variants,detail


def projections(g,arms):
    _,scopes,filters,_ = next(iter(arms.values()))
    for scope in scopes:
        for tag in filters:
            by = {k:keys[sets[scope]&votes[tag]] for k,(keys,sets,votes,_) in arms.items()}
            if len(by)>1:
                u,n = np.unique(np.concatenate(list(by.values())),return_counts=True)
                by.update(union=u,repeated=u[n>=2])
            for name,keys in by.items():
                now,cpu = time.monotonic(),time.process_time()
                pred,keep,joins = merge(g,keys)
                yield f"{scope}_{name}_{tag}",pred,keys[keep],joins,dict(
                    wall_s=time.monotonic()-now,cpu_s=time.process_time()-cpu,oversized=int((~keep).sum()))


def check(name,path):
    ref = {(r["experiment"],r["endpoint"]):r for r in rows(HERE/"R224_scores.tsv") if r["dataset"]==name}
    count = 0
    for r in rows(path):
        key = r["experiment"],r["endpoint"]
        if key in ref:
            if any(r[k]!=ref[key][k] for k in ("tp","fp","fn","precision","recall","f1","groups","native","joins")):
                raise ValueError(("Control mismatch",key))
            count += 1
    if count!=2*len(MODES)*4*(3 if name=="qfo" else 1):
        raise ValueError(("Missing control",count))


def run(name,dest,parent):
    screen.driver.validate()
    dest.mkdir()
    clock = {}
    with timed(clock,"input"):
        d = Dataset(name)
        src = cache(d,"R135","phy")
        prior = cache(d,"R201","prior")
        before = controls(d)[-1]["phy"]
        h = rec.Leaders(*(prior[k] for k in ("offset","target","score","runner")))
        modes = MODES if parent=="R223" else screen.eligible()
        root = REC/f"results/{parent}-{name}"
        if parent not in ("R223","R298") or (parent=="R298" and list(modes)!=read(root/"verified.json")["modes"]):
            raise ValueError("Invalid tree contexts")
    with timed(clock,"competition"):
        arms = {k:features(src["groups"],src["keys"],d.sp,h,cache(d,parent,k)) for k in modes}
        table(dest/"counts.tsv",[dict(experiment=k,**v[-1]) for k,v in arms.items()])
    with timed(clock,"scores"):
        score(d,dest,src,before,projections(src["groups"],arms))
        if parent=="R223":
            check(name,dest/"scores.tsv")
    write(dest/"verified.json",dict(dataset=name,clock=clock,source=digest(__file__),parent=digest(root/"verified.json"),
          job=os.environ["SLURM_JOB_ID"],files={f.name:digest(f) for f in dest.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2],sys.argv[3])
