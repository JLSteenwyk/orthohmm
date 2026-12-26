"""R224. Reconcile new evidence without contradicting existing native relationships."""
import os
import sys
import time

import numpy as np
from numba import njit

import flow_score as flow
from common import REC,digest,timed,write
from flow_trees import MODES
from reference import Dataset,contains
from report import table
from screen_combine import cache
from screen_islands import controls
from screen_outgroup import score
from score_shadow import validated
from stress_cli import validate


def compatible(g,prior,a):
    """Test old sources for one root and exact equality of internal pair sets."""
    n=len(g)
    family=a["family"]
    inside=family>=0
    selected=np.flatnonzero(inside)
    root=a["roots"]
    owner=np.full(n,-1,np.int64)
    owner[g[selected]]=family[selected]
    if not np.array_equal(owner[g],family):
        raise ValueError("Partial assignment")
    new_root=np.full(n,-1,np.int64)
    new_root[g[selected]]=root[selected]
    split=np.zeros(n,bool)
    split[g[selected[root[selected]!=new_root[g[selected]]]]]=True
    k=a["keys"]
    x,y=np.divmod(k,n)
    extra=np.zeros(n,bool)
    extra[g[x[(g[x]==g[y])&~contains(prior,k)]]]=True
    touched=prior[inside[prior//n]|inside[prior%n]]
    missing=touched[~contains(k,touched)]
    lost=np.zeros(n,bool)
    lost[g[missing//n]]=True
    lost[g[missing%n]]=True
    bad=lost|split|extra
    injured=np.unique(family[inside&bad[g]])
    local=(g[x]!=g[y])&~bad[g[x]]&~bad[g[y]]
    global_ok=local&~np.isin(family[x],injured)
    detail=dict(sources=int(np.sum(owner>=0)),split=int(split.sum()),new_inside=int(extra.sum()),
          missing=int(len(missing)),contradicted_blocks=len(injured),total=int((g[x]!=g[y]).sum()),
          local=int(local.sum()),global_ok=int(global_ok.sum()))
    return local,global_ok,detail


def assess(g,prior,arms,z):
    report=[]
    votes=z["votes"]
    local=np.zeros_like(votes,bool)
    globally_ok=np.zeros_like(local)
    for j,k in enumerate(MODES):
        arm=arms[k]
        loc,full,detail=compatible(g,prior,arm)
        i=np.searchsorted(z["keys"],arm["keys"])
        local[i,j]=loc
        globally_ok[i,j]=full
        report.append(dict(experiment=k,**detail))
    return dict(local=local,global_ok=globally_ok),report


@njit(cache=True)
def merge(g,keys,cap=300):
    """Discard a whole oversized component instead of greedily taking its first arcs."""
    n=len(g)
    size=np.bincount(g)
    parent=np.arange(len(size),dtype=np.int32)
    for key in keys:
        a,b=g[key//n],g[key%n]
        if a==b:
            raise ValueError("Internal new call")
        while parent[a]!=a:
            a=parent[a]
        while parent[b]!=b:
            b=parent[b]
        if a!=b:
            if size[a]<size[b] or (size[a]==size[b] and a>b):
                a,b=b,a
            parent[b]=a
            size[a]+=size[b]
    joins=0
    valid=np.ones(len(size),np.bool_)
    for i in range(len(parent)):
        node=i
        while parent[node]!=node:
            node=parent[node]
        parent[i]=node
        valid[i]=size[node]<=cap
        if i!=node and valid[i]:
            joins+=1
    for i in range(len(size)):
        if not valid[i]:
            parent[i]=i
    return parent[g].astype(g.dtype),valid[g[keys//n]],joins


def anchored(g,keys):
    a,b=g[keys//len(g)],g[keys%len(g)]
    pair=np.minimum(a,b).astype(np.int64)*len(g)+np.maximum(a,b)
    _,ix,count=np.unique(pair,return_inverse=True,return_counts=True)
    return count[ix]>=2


def variants(g,z,allowed):
    for scope,ok in allowed.items():
        prefix=scope+"_"
        valid=ok.any(axis=1)
        keys=z["keys"][valid]
        mask=ok[valid]
        hp=mask&z["high"][valid]
        high=hp.any(axis=1)
        tree=(mask&z["tree"][valid]).any(axis=1)
        good=(~mask|hp).all(axis=1)
        block=np.sort(np.where(mask,z["votes"][valid],0),axis=1)
        independent=(block[:,1]>0)&(block[:,2]>block[:,1])
        independent|=(block[:,0]>0)&(block[:,0]<block[:,1])
        several=mask.sum(axis=1)>=2
        anchor=anchored(g,keys)
        direct=z["margin"][valid].max(axis=1)>=0
        mutual=z["margin"][valid].min(axis=1)>=0
        gap=z["margin"][valid].min(axis=1)>=.1
        for j,k in enumerate(MODES):
            subset=mask[:,j]
            witness=np.zeros(len(keys),bool)
            witness[subset]=anchored(g,keys[subset])
            for tag,use in (("all",subset),("tree",subset&z["tree"][valid,j]),("high",hp[:,j]),
                            ("direct",subset&direct),("mutual",subset&mutual),("two",witness)):
                yield prefix+k+"_"+tag,keys[use]
        for group,keep in (("any",mask.any(axis=1)),("majority",several),("distinct",independent),
                           ("parent",z["parent"][valid])):
            for label,rule in (("all",keep),("high",high),("two",anchor),("two_high",anchor&high),
                               ("mutual",mutual),("consistent",good&tree&direct),("strong",gap&good)):
                yield prefix+group+"_"+label,keys[keep&rule]


def projections(g,z,allowed):
    for name,keys in variants(g,z,allowed):
        t=time.monotonic(),time.process_time()
        new,kept,joins=merge(g,keys)
        yield name,new,keys[kept],joins,dict(wall_s=time.monotonic()-t[0],
                           cpu_s=time.process_time()-t[1],oversized=int((~kept).sum()))


def run(d,dest):
    validate()
    dest.mkdir()
    clock={}
    with timed(clock,"input"):
        control=controls(d)[-1]["phy"]
        source=cache(d,"R135","phy")
        arms={k:cache(d,"R223",k) for k in MODES}
        prior=cache(d,"R201","prior")
        h=flow.rec.Leaders(*(prior[k] for k in ("offset","target","score","runner")))
        old=validated(REC/f"results/R010-{d.name}")["pairs"]
    with timed(clock,"compatibility"):
        z=flow.evidence(arms,h,d.sp,old)
        eligible,report=assess(source["groups"],source["keys"],arms,z)
        np.savez_compressed(dest/"evidence.npz",**z,**eligible)
        table(dest/"compatibility.tsv",report)
    with timed(clock,"scores"):
        score(d,dest,source,control,projections(source["groups"],z,eligible))
    write(dest/"verified.json",dict(dataset=d.name,job=os.environ["SLURM_JOB_ID"],clock=clock,
           code=digest(__file__),method=digest(flow.__file__),
           files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(Dataset(sys.argv[1]),REC/"results"/sys.argv[2])
