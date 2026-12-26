"""R525. Conditional HMM graph partitions: coverage, contamination, oracle bounds."""
import os
import sys

import numpy as np
import global_flow as flow
import tree_transfer as cross
from common import HERE,REC,digest,read,write,timed
from flow_capacity import ceiling
from reference import Dataset
from report import table
from scores import Outcome,group_stats,fragmentation
from screen_combine import cache


def canonical(groups):
    return np.unique(groups,return_inverse=True)[1].astype(np.int32)


def stable(substrate,original):
    """Which genes have all members of their current group in a single new block?"""
    if len(substrate)!=len(original) or np.any(original<0) or np.any(substrate<0):
        raise ValueError("Bad partition")
    lo=np.full(int(original.max())+1,len(original),np.int32)
    hi=np.full_like(lo,-1)
    np.minimum.at(lo,original,substrate)
    np.maximum.at(hi,original,substrate)
    return lo[original]==hi[original]


def consensus(a,b):
    if len(a)!=len(b) or np.any(a<0) or np.any(b<0) or max(a.max(),b.max())>=len(a):
        raise ValueError("Invalid groups")
    return canonical(a.astype(np.int64)*len(b)+b)


def inputs(d):
    groups={}
    pins={}
    for run,stage in (("R524a","native"),("R524b","conditional")):
        base=REC/f"results/{run}-{d.name}"
        verified=read(base/"verified.json")
        if (verified["code"]!=digest(flow.__file__) or verified["dataset"]!=d.name or
            verified["stage"]!=stage or verified["program"]!=flow.MCL
            or any(digest(base/key)!=v for key,v in verified["files"].items())):
            raise ValueError("Alternative graph not verified")
        pins[run]=digest(base/"verified.json")
        g=np.load(base/"partition.npy")
        if len(g)!=d.n or not np.array_equal(g,canonical(g)):
            raise ValueError("Gene count or group indexing")
        groups[stage]=g
    groups["consensus"]=consensus(groups["native"],groups["conditional"])
    prior=REC/f"results/R001-{d.name}"
    record=read(prior/"replay.json")
    for k in ("initial","pre_refine"):
        path=prior/(k+".npy")
        if digest(path)!=record["files"][path.name]:
            raise ValueError("Leiden result differs")
        groups[k]=np.load(path)
    groups["candidate"]=d.groups("candidate")
    return groups,pins


def bounds(ref,g,old,control,candidate,groups):
    oh,of=control["phy"]
    sizes=np.bincount(g)[g]
    extra=ref.positive&~oh.tp
    x,y=ref.x,ref.y
    pre=groups["pre_refine"]
    both=stable(g,old)
    agree=(groups["consensus"][x]==groups["consensus"][y])
    for cap in (0,200,500,1000):
        inside=ref.eligible&(g[x]==g[y])
        if cap:
            inside&=sizes[x]<=cap
        for name,scope in (("all",inside),("intact",inside&both[x]&both[y])):
            add=extra&scope
            outside=~candidate
            beyond=outside&(pre[x]!=pre[y])
            yield dict(endpoint=ref.name,scope=name,cap=cap,
                **ceiling(ref,oh,scope),of_only_total=int((extra&of.tp).sum()),
                of_only=int((of.tp&add).sum()),of_beyond=int((of.tp&add&beyond).sum()),
                consensus=int((agree&add).sum()),outside_candidate=int((add&outside).sum()),
                outside_candidate_and_pre=int((add&beyond).sum()),
                groups=int(np.unique(g[x[add]]).size),families=int(np.unique(ref.fi[add]).size))


def census(g,old,sp,original):
    size=np.bincount(g)
    within=np.unique(g.astype(np.int64)*len(g)+old)
    mixture=np.bincount(within//len(g),minlength=len(size))
    intact=stable(g,old)
    yield dict(scope="all",**group_stats(g,sp),intact_genes=int(intact.sum()))
    for cap in (200,500,1000):
        selected=(mixture>1)&(size>=2)&(size<=cap)
        mask=selected[g]
        unique=np.unique(g[mask].astype(np.int64)*len(g)+sp[mask])
        counts=np.bincount(unique//len(g),minlength=len(size))
        needs=selected&(counts>1)&(size>counts)
        outside=~stable(original,g)
        yield dict(scope=str(cap),affected=int(mask.sum()),rebuild=int(needs.sum()),
            tree_genes=int(size[needs].sum()),outside_candidate=int((mask&outside).sum()),
            intact_genes=int((mask&intact).sum()),tree_outside=int((needs[g]&outside).sum()))


def run(ds,dest):
    flow.source.validate()
    dest.mkdir()
    clock={}
    with timed(clock,"input"):
        d=Dataset(ds)
        original,ctrl,_=cross.controls(d)
        groups,pins=inputs(d)
        old=cache(d,"R135","phy")["groups"]
        groups["OF3_MCL"]=original["OF3_MCL"]
        groups["R135_groups"]=old
    scores=[]
    capacity=[]
    inventory=[]
    for stage,g in groups.items():
        with timed(clock,stage):
            can=groups["candidate"]
            inventory.extend(dict(stage=stage,**r) for r in census(g,old,d.sp,can))
            for r in d.refs:
                oh,of=ctrl[r.name]["phy"]
                state=Outcome(r,groups=g)
                scores.append(dict(endpoint=r.name,stage=stage,semantics="group_closure",
                    **state.summary,**state.change(oh),**fragmentation(r,g)))
                candidate=(can[r.x]==can[r.y])&r.eligible
                capacity.extend(dict(stage=stage,**q)
                    for q in bounds(r,g,old,ctrl[r.name],candidate,groups))
                if stage=="OF3_MCL" and state.summary!=ctrl[r.name]["seq"][1].summary:
                    raise ValueError("Inconsistent external score")
    table(dest/"closure.tsv",scores)
    table(dest/"bounds.tsv",capacity)
    table(dest/"costs.tsv",inventory)
    write(dest/"verified.json",dict(dataset=ds,job=os.environ["SLURM_JOB_ID"],clock=clock,
           code=digest(__file__),source=pins,controls=digest(HERE/"R330_scores.tsv"),
           files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
