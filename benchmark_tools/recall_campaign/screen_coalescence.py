"""R585/R586. Require recent-copy paths before accepting an intact proposed union."""
import os
import sys
import time

import numpy as np

import copy_coalescence as cc
from common import REC,HERE,digest,read,timed,write
from panel import rows
from report import table

screen,ti,pi = cc.screen,cc.ti,cc.screen.pi


def inputs(d,mode):
    path = REC/f"results/R584-{d.name}/verified.json"
    proof = read(path)
    g,prior,_,stamp = screen.load(d,mode)
    source = REC/f"results/R576-{d.name}/verified.json"
    if (proof["code"]!=digest(cc.__file__) or proof["source"]!=digest(source)
        or proof["stamps"][mode]!=stamp or proof["dataset"]!=d.name):
        raise ValueError("Wrong coalescence archive")
    old = "R577" if mode=="seq" else "R578"
    ref = {(r["experiment"],r["endpoint"]):r for r in rows(HERE/f"{old}_scores.tsv")
           if r["dataset"]==d.name}
    return g,prior,ref,digest(path)


def choose(entries):
    qualified = [r for r in entries if r["advance"]=="True" and
                 r["experiment"].split(".",1)[1] in cc.STYLES[2:]]
    if not qualified:
        return None
    return min(qualified,key=lambda r:(-float(r["mean_F1"]),-float(r["primary_mean_F1"]),
                                       r["experiment"]))["experiment"]


def project(d,mode):
    raw = ti.cache(d,"R576",mode+"_targeted")
    for key in cc.METHODS:
        proposal = ti.cache(d,"R584",mode+"_"+key)
        owner,roots,passed = (proposal[k] for k in ("owner","roots","passed"))
        if (not np.array_equal(raw[key+".only"],owner)
                or not np.array_equal(roots,np.flatnonzero(np.bincount(owner)>1))
                or passed.shape!=(len(roots),len(cc.STYLES)) or not passed[:,0].all()):
            raise ValueError("Invalid projection")
        for style in cc.STYLES:
            start,cpu = time.monotonic(),time.process_time()
            candidate = cc.apply(owner,roots,passed,style)
            if (not np.array_equal(owner[candidate],owner)
                    or style=="all" and not np.array_equal(candidate,owner)):
                raise ValueError("Invalid guard")
            yield key,style,candidate,dict(selection_s=time.monotonic()-start,
                                          selection_cpu_s=time.process_time()-cpu)


def run(ds,dest,mode):
    ti.validate()
    dest.mkdir()
    clock = {}
    with timed(clock,"inputs"):
        d = ti.Dataset(ds)
        baseline = ti.controls(d)[-1]
        g,selected,original,stamp = inputs(d,mode)
        current = pi.evaluation(d,mode,g,selected)
    with timed(clock,"score"):
        result = []
        for key,style,owner,cost in project(d,mode):
            for item in pi.metrics(d,mode,g,owner,selected,current,baseline):
                previous = original["targeted."+key+".only.all",item["endpoint"]]
                if style=="all":
                    pi.recheck(item,previous,"extra_pairs","joins")
                if any(item[name]>int(previous[name]) for name in
                       ("vs_selected_added_tp","vs_selected_added_fp","extra_pairs","joins")):
                    raise ValueError("Non-subset projection")
                result.append(dict(experiment=key+"."+style,**item,**cost))
        if len(result)!=54*len(d.refs) or len({v["experiment"] for v in result})!=54:
            raise ValueError("Incomplete screen")
        table(dest/"scores.tsv",result)
    ti.validate()
    write(dest/"verified.json",dict(dataset=ds,mode=mode,source=stamp,code=digest(__file__),
            job=os.environ["SLURM_JOB_ID"],clock=clock,files={"scores.tsv":digest(dest/"scores.tsv")}))


if __name__=="__main__":
    run(sys.argv[1], REC/"results"/sys.argv[2],sys.argv[3])
