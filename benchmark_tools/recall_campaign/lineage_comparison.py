"""R455. Evaluate block consensus with a common ancestral copy budget."""
import os
import sys
import time

import numpy as np

import contrast_transfer as contrast
import contrast_effect as precedent
import lineage_capacity as study
import event_score as prior
from common import HERE,REC,digest,timed,write
from reference import Dataset,contains
from screen_combine import cache


def annotated(d,source):
    z = study.load(d,source)
    earlier = precedent.external(d,source)
    z["strict"] = np.zeros(len(z["keys"]),bool)
    z["local"] = np.full(len(z["keys"]),np.inf)
    z["site_pass"] = np.zeros(len(z["keys"]),bool)
    observed = z["prior"]
    old = earlier["keys"]
    if not np.array_equal(contains(old,z["keys"]),observed):
        raise ValueError("Partial reconciliation")
    ix = np.searchsorted(old,z["keys"][observed])
    for k in ("rbh","direct"):
        if not np.array_equal(z[k][observed],earlier[k][ix]):
            raise ValueError("Independent HMM search mismatch")
    z["strict"][observed] = earlier["strict"][ix]
    calibrated = earlier["valid"][ix]&(earlier["votes"][ix]>=3)
    rate = earlier["local"][ix]
    z["local"][observed] = np.where(calibrated,rate,np.inf)
    z["site_pass"][observed] = contrast.site_mask(earlier["site"][ix])
    return z


def agreement(z):
    raw = z["raw"]>1.e-10
    corrected = z["centered"]>1.e-10
    yield "both",raw&(corrected|~z["rivals"])
    yield "raw",raw
    yield "any",raw|corrected


def rank(z):
    return np.lexsort((z["keys"],-np.maximum(z["raw"],z["centered"]),-z["identity"],
                       ~z["prior"],~z["direct"],~z["rbh"]))


def support(z):
    yield "block",z["block_rbh"]>0
    yield "hit",z["direct"]
    yield "best",z["rbh"]
    yield "complete",z["block_direct"]==z["members"]


def unanimous(z,positive):
    return np.bincount(z["edge"],positive)[z["edge"]]==z["members"]


def nominations(z):
    calibrated = z["strict"]&(z["local"]>=1./1.5)&(z["local"]<=1.5)
    evidence = calibrated&z["site_pass"]
    axes = [("any",np.ones(len(calibrated),bool)),("old",z["prior"]),("strict",z["strict"]),
            ("calibrated",calibrated),("sites",evidence),("all_sites",unanimous(z,evidence))]
    for name,select in agreement(z):
        for mode,consistent in axes:
            for rule,keep in support(z):
                yield f"{name}:{mode}:{rule}",select&consistent&keep


def variants(g,sp,z,decisions):
    keys = z["keys"]
    state = prior.merge.inventory(g,sp,keys)
    order = rank(z)
    for label,valid in decisions:
        start,cpu = time.monotonic(),time.process_time()
        idx = order[valid[order]]
        new,extra,joins = prior.merge.selected(g,keys,state,idx,4)
        yield label,new,extra,joins,dict(wall_s=time.monotonic()-start,cpu_s=time.process_time()-cpu,
                proposed=len(idx),blocked=len(idx)-len(extra))


def run(name,dest):
    study.validate()
    dest.mkdir()
    clock = {}
    with timed(clock,"load"):
        if sum(float(v["max_gain"]) for v in study.rows(HERE/"R454_bounds.tsv") if v["channel"]=="all")/5<.002:
            raise ValueError("Insufficient scope")
        d = Dataset(name)
        source = cache(d,"R135","phy")
        z = annotated(d,source)
        baseline = prior.controls(d)[-1]["phy"]
    with timed(clock,"measure"):
        cases = variants(source["groups"],d.sp,z,nominations(z))
        prior.score(d,dest,source,baseline,cases)
    write(dest/"verified.json",dict(dataset=name,clock=clock,job=os.environ["SLURM_JOB_ID"],
          source=digest(HERE/"R454_bounds.tsv"),stage=digest(study.__file__),code=digest(__file__),
          files={"scores.tsv":digest(dest/"scores.tsv")}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
