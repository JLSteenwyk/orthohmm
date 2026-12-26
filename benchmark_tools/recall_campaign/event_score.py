"""R426. Branch-calibrated hypotheses checked against complete group and pair endpoints."""
import os
import sys
import time

import numpy as np
import teacher_merge as merge
from common import HERE,REC,timed,write,digest
from reference import Dataset,contains
from screen_combine import cache
from screen_islands import controls
from screen_outgroup import score
from event_diagnostic import cohort,validate


def hypotheses(z):
    a = z["local"]
    eligible = z["valid"] & (z["votes"]>=3)
    both = eligible & (a>=.5) & (a<=2.)
    joint = both.copy()
    for key in ("global_rate","split"):
        joint &= (z[key]>=.5)&(z[key]<=2.)
    for time_id,possible in (("base",np.ones(len(a),bool)),("short",eligible&(a<=2.)),
             ("band",both),("narrow",eligible&(a>=1./1.5)&(a<=1.5)),("concordant",joint)):
        for mapping in ("all","strict"):
            take = possible & z["strict"] if mapping=="strict" else possible
            h,w = z["rbh"],z["inside"]
            for witness,supported in (("rbh",h),("inside",w),("both",h&w),("either",h|w)):
                yield f"{time_id}:{mapping}:{witness}",take&supported


def rank(z):
    disagreement = np.abs(np.log(np.maximum(1e-10,z["local"])))
    disagreement[~z["valid"]] = np.inf
    return np.lexsort((z["keys"],disagreement,~z["strict"],~z["rbh"],~(z["inside"]&z["rbh"])))


def variants(g,sp,prior,z):
    keys = z["keys"]
    a,b = np.divmod(keys,len(g))
    active = g[a]!=g[b]
    new = {k:v[active] for k,v in z.items()}
    keys = new["keys"]
    if contains(prior,keys).any():
        raise ValueError("Membership mismatch")
    state = merge.inventory(g,sp,keys)
    order = rank(new)
    for label,ok in hypotheses(new):
        choices = order[ok[order]]
        for cap in (1,4):
            wall,cpu = time.monotonic(),time.process_time()
            post,added,joins = merge.selected(g,keys,state,choices,cap)
            yield f"{label}:{cap}",post,added,joins,dict(wall_s=time.monotonic()-wall,cpu_s=time.process_time()-cpu,
                                     nominations=len(choices),blocked=len(choices)-len(added))


def run(name,dest):
    validate()
    clock = {}
    dest.mkdir()
    with timed(clock,"evidence"):
        d = Dataset(name)
        z = cohort(d)
        old = controls(d)[-1]["phy"]
        baseline = cache(d,"R135","phy")
    with timed(clock,"assessment"):
        score(d,dest,baseline,old,variants(baseline["groups"],d.sp,baseline["keys"],z))
    write(dest/"verified.json",dict(dataset=name,job=os.environ["SLURM_JOB_ID"],clock=clock,
          code=digest(__file__),parent=digest(HERE/"R424_jobs.tsv"),files={"scores.tsv":digest(dest/"scores.tsv")}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
