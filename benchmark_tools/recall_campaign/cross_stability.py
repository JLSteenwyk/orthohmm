"""R272. Does repeated site evidence complement robust tree-root and member-set support?"""
from itertools import combinations
import os
import sys
import time

import numpy as np

from common import REC,digest,write,timed
import flow_compatibility as groups
import joint_witness as joint
from reference import Dataset,contains
from report import table
from screen_combine import cache
import screen_envelope as root
from screen_flow_witness import projections as external
from screen_islands import controls
import screen_jackknife as site
from screen_outgroup import score
from stress_cli import validate

PLAN = {"S":("R249","local_4_block_wider"),"W":("R236","global_ok_H_paired"),
        "C":("R224","global_ok_C2_mutual"),"T":("R247","block_ties_strict_dual"),
        "H":("R247","block_ties_overlap_H_strict")}
SOURCES = dict(S=("H2",),W=("H2",),C=("C2",),T=groups.MODES,H=("H2",))


def proposals(d,g):
    shared = cache(d,"R224","evidence")
    perturb = cache(d,"R248","stability")
    counts = cache(d,"R235","witness")
    uncertainty = cache(d,"R246b","roots")
    p = {}
    for tag,generator in (("S",site.projections(g,perturb,shared,counts)),
                          ("W",external(g,shared,counts)),
                          ("C",groups.projections(g,shared,{"global_ok":shared["global_ok"]}))):
        p[tag] = next(row[2] for row in generator if row[0]==PLAN[tag][1])
    find = {PLAN[k][1]:k for k in ("H","T")}
    for name,_,keys,*_ in root.projections(g,shared,uncertainty):
        if name in find:
            p[find.pop(name)] = keys
        if not find:
            break
    if find or (not contains(p["S"],p["H"]).all()):
        raise ValueError("Expected strict H subset of S absent")
    return p


def veto(k,n,tree):
    x,y = np.divmod(k,n)
    f = tree["family"]
    comparable = (f[x]>=0)&(f[x]==f[y])
    return comparable&~contains(tree["keys"],k)


def pool(g,p):
    a,b = p
    common = np.intersect1d(a,b,assume_unique=True)
    return dict(first=len(a),second=len(b),shared=len(common),unique_first=len(a)-len(common),
        unique_second=len(b)-len(common),parents_first=len(np.unique(g[np.r_[a//len(g),a%len(g)]])),
        parents_second=len(np.unique(g[np.r_[b//len(g),b%len(g)]])))


def emit(label,g,keys,vetoed=0):
    start = time.monotonic(),time.process_time()
    pred,ok,n = groups.merge(g,keys)
    return label,pred,keys[ok],n,dict(wall_s=time.monotonic()-start[0],cpu_s=time.process_time()-start[1],
                                  oversized=int((~ok).sum()),vetoed=vetoed)


def compose(g,p,trees):
    for code in PLAN:
        yield emit(code,g,p[code])
    for sequence in ("SC","ST","WC","WT","CT","SCT","WCT"):
        for order in (sequence,sequence[::-1]):
            start = time.monotonic(),time.process_time()
            new,calls,n,rejected = joint.reserve(g,[p[tag] for tag in order])
            yield "priority_"+order,new,calls,n,dict(wall_s=time.monotonic()-start[0],
                cpu_s=time.process_time()-start[1],oversized=0,vetoed=rejected)
        union = np.unique(np.concatenate([p[tag] for tag in sequence]))
        yield emit("union_"+sequence,g,union)
        contexts = sorted({k for tag in sequence for k in SOURCES[tag]})
        reject = np.logical_or.reduce([veto(union,len(g),trees[k]) for k in contexts])
        yield emit("agreed_"+sequence,g,union[~reject],int(reject.sum()))


def run(d,dest):
    validate()
    dest.mkdir()
    clock = {}
    with timed(clock,"load"):
        source = cache(d,"R135","phy")
        g = source["groups"]
        control = controls(d)[-1]["phy"]
        trees = {k:cache(d,"R223",k) for k in groups.MODES}
    with timed(clock,"candidates"):
        arms = proposals(d,g)
        overlap = [dict(first_method=a,second_method=b,**pool(g,[arms[a],arms[b]]))
                   for a,b in combinations(PLAN,2)]
        table(dest/"overlap.tsv",overlap)
        np.savez_compressed(dest/"arms.npz",**arms)
    with timed(clock,"screen"):
        score(d,dest,source,control,compose(g,arms,trees))
        joint.verify(d,dest,PLAN)
    write(dest/"verified.json",dict(dataset=d.name,job=os.environ["SLURM_JOB_ID"],
          source=digest(__file__),clock=clock,plan=PLAN,
          files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(Dataset(sys.argv[1]),REC/"results"/sys.argv[2])
