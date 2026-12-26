"""R408. Prioritized union of explicit coalescence, calibration and parsimony calls."""
import os
import sys
import time

import numpy as np
import local_score as study
import teacher_merge as merge
from common import HERE,REC,digest,timed,write
from panel import rows
from partial_review import source
from reference import Dataset,contains
from screen_combine import cache
from screen_islands import controls
from screen_outgroup import score

SOLO = {"1:none:none":("R402","balanced:local:either:all"),
        "0:open:none":("R396","calibrated_mutual_1"),
        "0:none:all":("R407","weak90_d1:strict:novel:4")}


def nominate(g,h,c,d):
    n = len(g)
    hk = h["keys"]
    chosen = ((g[hk//n]!=g[hk%n]) & (h["gap"]>=.1) & (h["tree"]|h["rbh"]))
    first = np.lexsort((hk,-h["affinity"],-h["gap"],-h["floor"]))
    hierarchy = hk[first[chosen[first]]]
    ck = c["keys"]
    chosen = c["calibrated"]&c["mutual"]
    order = np.lexsort((ck,-c["p"]))
    primary = ck[order[chosen[order]]]
    dk = d["keys"]
    masks = dict(none=primary[:0],open=primary,
                 unanimous=primary[contains(dk[d["flags"]>=3],primary)],
                 strict=primary[contains(dk[d["flags"]==7],primary)])
    novel = (d["flags"]==7)&~d["old"]&(g[dk//n]!=g[dk%n])
    order = np.lexsort((dk,~d["direct"],~d["rbh"]))
    extra = dk[order[novel[order]]]
    if np.intersect1d(primary,extra).size:
        raise ValueError("Control and novel pairs overlap")
    return hierarchy,masks,extra


def apply(g,sp,ordered,limit):
    if not len(ordered):
        return g,np.empty(0,np.int64),0
    keys,first = np.unique(ordered,return_index=True)
    same = g[keys//len(g)]==g[keys%len(g)]
    if same.all():
        return g,keys,0
    state = merge.inventory(g,sp,keys[~same])
    after,k,joins = merge.selected(g,keys[~same],state,np.argsort(first[~same]),limit)
    return after,np.union1d(k,keys[same]),joins


def join(g,sp,h,c,d,untouched):
    old,added,a = apply(g,sp,np.r_[h,c],1)
    if untouched and len(d):
        # A root may keep its label in a union. Mark all joined inputs.
        changed = np.bincount(g)[g]!=np.bincount(old)[old]
        d = d[~changed[d//len(g)]&~changed[d%len(g)]]
    after,last,b = apply(old,sp,d,4)
    return after,np.union1d(added,last),a+b


def variants(g,sp,h,c,d):
    for use in (0,1):
        for policy,keys in c.items():
            for scope in ("none","untouched","all"):
                if not use and policy=="none" and scope!="all":
                    continue
                left = h if use else h[:0]
                right = d if scope!="none" else d[:0]
                start,cpu = time.monotonic(),time.process_time()
                new,pairs,n = join(g,sp,left,keys,right,scope=="untouched")
                cost = dict(wall_s=time.monotonic()-start,cpu_s=time.process_time()-cpu,
                            candidates_h=len(left),candidates_c=len(keys),candidates_d=len(right))
                yield f"{use}:{policy}:{scope}",new,pairs,n,cost


def check(name,dest):
    actual = {(r["experiment"],r["endpoint"]):r for r in rows(dest/"scores.tsv")}
    if len({k for k,e in actual})!=22:
        raise ValueError("Missing arm")
    for code,(tag,previous) in SOLO.items():
        control = [r for r in rows(HERE/f"{tag}_scores.tsv")
                   if r["experiment"]==previous and r["dataset"]==name]
        if not control:
            raise ValueError("Absent prior control")
        for r in control:
            now = actual[code,r["endpoint"]]
            if any(r[k]!=now[k] for k in ("precision","recall","f1","tp","fp","fn","groups",
                         "singletons","all_pairs","cross_pairs","cross_coverage","joins","extra_pairs")):
                raise ValueError("Single mechanism mismatched: "+code)


def run(name,dest):
    study.design.model.prior.validate()
    dest.mkdir()
    clock,inputs = {},{}
    with timed(clock,"load"):
        for tag in ("R396","R401","R406"):
            r, = (q for q in rows(HERE/f"{tag}_jobs.tsv") if q["dataset"]==name)
            source(REC/f"results/{tag}-{name}",r["sha256"])
            inputs[tag] = r["sha256"]
        d = Dataset(name)
        base = cache(d,"R135","phy")
        old = controls(d)[-1]["phy"]
        props = nominate(base["groups"],cache(d,"R401","balanced"),cache(d,"R396","proposed"),
                         cache(d,"R406","weak90_d1"))
    with timed(clock,"score"):
        score(d,dest,base,old,variants(base["groups"],d.sp,*props))
        check(name,dest)
    write(dest/"verified.json",dict(dataset=name,job=os.environ["SLURM_JOB_ID"],clock=clock,
           code=digest(__file__),inputs=inputs,files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
