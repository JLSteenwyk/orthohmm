"""R433. Fix disjoint original-tree and weak-resolution recovery, no tuning."""
import os
import sys

import numpy as np

import event_joint as event
from common import HERE,REC,digest,timed,write
from reference import Dataset,contains
from panel import rows
from report import table
from scores import Outcome,group_stats,fragmentation
from screen_combine import cache
from screen_inparalogs import addition

A = ("R426","narrow:strict:rbh:4")
B = ("R432","weak70_both:strict:leader")


def check(g,new,sp,prior,external,internal):
    for pairs,inside in ((external,False),(internal,True)):
        x,y = np.divmod(pairs,len(g))
        if (np.any(np.diff(pairs)<=0) or np.any(x>=y) or np.any(sp[x]==sp[y])
            or contains(prior,pairs).any() or np.any(new[x]!=new[y]) or np.any((g[x]==g[y])!=inside)):
            raise ValueError("Non-disjoint or wrong source")
    return np.sort(np.r_[external,internal])


def align_gate(values,other):
    hit,margin,_,cross,*_ = values.T
    return (margin>0)&(hit>0)&(cross<=0)&(other==0)


def retained(d):
    bits = cache(d,"R430","resolutions")
    align = cache(d,"R119","evidence")
    votes = cache(d,"R123","votes")
    free = bits["unchanged"]==0
    if (not np.array_equal(bits["keys"],align["keys"]) or not np.array_equal(align["selected"],~free)
            or not np.array_equal(votes["keys"],bits["keys"][free])):
        raise ValueError("Missing retained proposals")
    strict = (bits["weak70_d1"]==7)&(bits["weak70_d2"]==7)
    which = np.flatnonzero(strict[free])
    ids = np.flatnonzero(free&strict)
    return bits["keys"][ids[align_gate(align["values"][ids],votes["other"][which])]]


def isolated(g,sp,native,z):
    pool,state = event.prepare(g,sp,native,z)
    tag,order = next(event.decisions(pool))
    if tag!="A":
        raise ValueError("Different proposal")
    return event.merge.selected(g,pool["keys"],state,order,4)


def reproduce(arm,r,out,n):
    label,rule = arm
    row, = (v for v in rows(HERE/(label+"_scores.tsv")) if v["experiment"]==rule and v["endpoint"]==r.name)
    if any(float(row[k])!=out.summary[k] for k in ("tp","fp","fn","precision","recall","f1")) or int(row["extra_pairs"])!=n:
        raise ValueError("Single-component score not replicated")


def run(name,dest):
    event.validate()
    dest.mkdir()
    clock = {}
    with timed(clock,"setup"):
        d = Dataset(name)
        source = cache(d,"R135","phy")
        g,native = source["groups"],source["keys"]
        baselines = event.controls(d)[-1]["phy"]
        z = cache(d,"R427","evidence")
    with timed(clock,"bridge"):
        new,external,count = isolated(g,d.sp,native,z)
    with timed(clock,"retained"):
        # On membership-only endpoints B has no effect; don't claim a
        # native pair count there without the corresponding alignments.
        inner = retained(d) if name=="qfo" else external[:0]
        extra = check(g,new,d.sp,native,external,inner)
        np.savez_compressed(dest/"candidate.npz",groups=new,external=external,internal=inner)
    records = []
    with timed(clock,"score"):
        stats = group_stats(new,d.sp)
        if len(np.unique(g))-count!=stats["groups"]:
            raise ValueError("Not the projected membership")
        for r,control in zip(d.refs,baselines,strict=True):
            before = Outcome(r,pairs=native) if r.qfo else Outcome(r,groups=g)
            one = addition(r,before,external) if r.qfo else Outcome(r,groups=new)
            reproduce(A,r,one,len(external))
            if r.qfo:
                two = addition(r,before,inner)
                reproduce(B,r,two,len(inner))
                out = Outcome(r,pairs=np.sort(np.r_[native,extra]))
                expected = addition(r,one,inner)
                if out.fp!=expected.fp or not np.array_equal(out.pred,expected.pred):
                    raise ValueError("Not disjoint")
            else:
                out = one
            records.append(dict(mode="phy",experiment="AB",endpoint=r.name,**out.summary,
                **stats,**fragmentation(r,new),**out.change(control),joins=count,external=len(external),
                internal=len(inner) if r.qfo else None,extra_pairs=len(extra) if r.qfo else None,
                native=len(native)+len(extra) if r.qfo else None,
                **{"vs_selected_"+k:v for k,v in out.change(before).items()}))
        table(dest/"scores.tsv",records)
    write(dest/"verified.json",dict(dataset=name,clock=clock,job=os.environ["SLURM_JOB_ID"],A=A,B=B,
         code=digest(__file__),origin=digest(event.__file__),files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
