"""R476. Complementary, conflict-checked rescues inside existing root HOGs only."""
import os
import sys

import numpy as np
from numba import njit
import contrast_score as contrast
import internal_transfer as previous
from common import HERE,REC,timed,write,digest
from panel import rows
from reference import Dataset,contains
from report import table
from scores import Outcome
from screen_combine import cache
from screen_divergence import assess
from screen_islands import controls

cc = previous.corners
assignment = previous.allocation.proposal
graph = assignment.graph
traces = assignment.evidence
CHECK = "weak70_certain:young.1.all"


@njit(cache=True)
def mutual(keys,sp,h):
    keep = np.zeros(len(keys),np.bool_)
    n = len(sp)
    for i,v in enumerate(keys):
        a,b = v//n,v%n
        x = graph.rec._find(sp,h,a,sp[b])
        y = graph.rec._find(sp,h,b,sp[a])
        keep[i] = (x>=0 and y>=0 and h.target[x]==b and h.target[y]==a and
                    h.score[x]>h.runner_up[x] and h.score[y]>h.runner_up[y])
    return keep


def evidence(sp,h,tree,prior,b):
    gap = traces.tracks(sp,h)
    positive,negative,_ = traces.observed(b,sp,tree,h,gap)[:,0,:].T
    t = (positive>0)&(negative==0)
    u = mutual(b,sp,h)
    free = graph.vacant(sp,prior)
    x,y = np.divmod(b,len(sp))
    open_pair = free[x,sp[y]]&free[y,sp[x]]
    for kind,use in [("track",t),("best",u),("both",u&t)]:
        yield kind,b[use]
        yield kind+"_open",b[use&open_pair]


def remove_competition(sp,first,extra):
    # Only fresh pairs allowed. A previous nomination for the same
    # gene/taxon slot cannot be silently turned into two partners.
    free = graph.vacant(sp,first)
    x,y = np.divmod(extra,len(sp))
    return extra[free[x,sp[y]]&free[y,sp[x]]]


def choices(sp,h,tree,prior,channels):
    a,n,b = [channels[k] for k in "ANB"]
    yield "A",a
    yield "N",n
    yield "B",b
    union = np.union1d(a,n)
    yield "AN",union
    yield "ANB",np.union1d(union,b)
    for label,extra in evidence(sp,h,tree,prior,b):
        yield label,extra
        for base,keys in (("A",a),("N",n),("AN",union)):
            guarded = remove_competition(sp,keys,extra)
            yield base+"_"+label,np.union1d(keys,guarded)


def compare(data):
    controls = {"A":("R325","A"),"N":("R325","N"),"AN":("R325","AN"),"B":("R441i",CHECK)}
    for variant,(name,rule) in controls.items():
        base = {r["endpoint"]:r for r in rows(HERE/(name+"_scores.tsv")) if r["experiment"]==rule}
        inspected = [r for r in data if r["experiment"]==variant]
        if (len(base)!=3 or len(inspected)!=3 or any(
            r[k]!=float(base[r["endpoint"]][k]) for r in inspected
                for k in ("precision","recall","f1","tp","fp","fn","extra_pairs"))):
            raise ValueError("Failed previous control: "+variant)


def run(name,dest):
    if name!="qfo":
        raise ValueError("No co-membership change")
    graph.validate()
    dest.mkdir()
    clock = {}
    with timed(clock,"load"):
        d = Dataset(name)
        source = cache(d,"R135","phy")
        old = controls(d)[-1]["phy"]
        baseline = [Outcome(r,pairs=source["keys"]) for r in d.refs]
        stored = cache(d,"R325","rules")
        internal = contrast.study.internal(d,source)
        keep, = (v for k,v in contrast.internal_rules(internal) if k==CHECK)
        b = internal["keys"][keep]
        channels = dict(A=stored["A"],N=stored["N"],B=b)
        tree = cc.mapping(d)
        metadata = cache(d,"R201","prior")
        h = graph.Leaders(*(metadata[k] for k in ("offset","target","score","runner")))
    with timed(clock,"options"):
        candidates = dict(choices(d.sp,h,tree,source["keys"],channels))
        np.savez_compressed(dest/"choices.npz",**candidates)
    with timed(clock,"scores"):
        results = assess(d,source,baseline,old,candidates.items())
        if len(results)!=3*29:
            raise ValueError("Wrong number of trials")
        compare(results)
        table(dest/"scores.tsv",results)
    write(dest/"verified.json",dict(dataset=name,job=os.environ["SLURM_JOB_ID"],clock=clock,
          source=digest(__file__),files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
