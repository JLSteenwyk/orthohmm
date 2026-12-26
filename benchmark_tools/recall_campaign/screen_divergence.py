"""Score the R170 pair-only diagnostic on verified fixed membership."""
import argparse
import os
import time

import numpy as np

from common import REC, write, timed, digest
from reference import Dataset, contains
from report import table
from scores import Outcome, group_stats
from screen_combine import cache
from screen_inparalogs import addition
from screen_islands import controls
import relative_divergence as model


def assess(d, source, prior, original, variants):
    g = source["groups"]
    stats = group_stats(g,d.sp)
    result = []
    for name,additional in variants:
        t,cpu = time.monotonic(),time.process_time()
        if (np.any(np.diff(additional)<=0) or contains(source["keys"],additional).any()
                or np.any(g[additional//d.n]!=g[additional%d.n])):
            raise ValueError("Unexpected or duplicated relationship")
        for r,b,o in zip(d.refs, original, prior):
            out = addition(r,o,additional)
            result.append(dict(mode="phy",experiment=name,endpoint=r.name,**out.summary,
                     **stats,**out.change(b),extra_pairs=len(additional),native=len(source["keys"])+len(additional),
                     **{"vs_selected_"+k:v for k,v in out.change(o).items()},
                     wall_s=time.monotonic()-t,cpu_s=time.process_time()-cpu))
    return result


def calls(d,clock):
    with timed(clock,"load"):
        source = cache(d,"R135","phy")
        prior = [Outcome(r,pairs=source["keys"]) for r in d.refs]
        _,_,_,g,before = controls(d)
        tree = cache(d,"R122","events")
        q = cache(d,"R119","evidence")
        votes = cache(d,"R123","votes")
        keys = tree["keys"]
        free = tree["codes"]>2
        if (not np.array_equal(q["keys"],keys) or not np.array_equal(q["selected"],~free)
                or not np.array_equal(votes["keys"],keys[free])
                or not np.array_equal(contains(source["keys"],keys),~free)):
            raise ValueError("Incompatible candidate")
    return source,prior,g,before["phy"],tree,q,votes,free


def run(d,dest,clock):
    source,prior,g,baseline,tree,q,votes,free = calls(d,clock)
    with timed(clock,"estimate"):
        all_scores = model.residuals(tree["keys"],d.sp,g,q["values"][:,0],tree["codes"]==1)
        np.savez(dest/"features.npz",**all_scores)
        features = {key:val[free] for key,val in all_scores.items()}
        event = {key:val[free] for key,val in tree.items()}
        print("admissible",len(event["keys"]),features["complete"].sum(),flush=True)
    with timed(clock,"screen"):
        rules = model.rules(features,q["values"][free],event,votes["vote"],votes["other"])
        result = assess(d,source,prior,baseline,((name,event["keys"][mask]) for name,mask in rules))
    table(dest/"scores.tsv",result)
    write(dest/"verified.json",dict(dataset=d.name,clock=clock,job=os.environ["SLURM_JOB_ID"],
          code=digest(__file__),method=digest(model.__file__),files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("dataset",choices=["qfo"])
    p.add_argument("run")
    args=p.parse_args()
    dest=REC/f"results/{args.run}"
    dest.mkdir(parents=True)
    clock={}
    with timed(clock,"dataset"):
        d=Dataset(args.dataset)
    run(d,dest,clock)
