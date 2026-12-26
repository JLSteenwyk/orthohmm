"""R444. Independent native and ancestral-set verification of the site-based decision."""
from concurrent.futures import ProcessPoolExecutor
import multiprocessing
import os
from statistics import mean
import sys

import contrast_transfer as trial
import disjoint_errors as quality
from common import HERE,REC,digest,timed,write,task_cpus
from panel import rows
from partial_review import source
from report import table


def review(i):
    p = REC/f"results/R443-p{i}"
    job, = (r for r in rows(HERE/"R443_jobs.tsv") if r["dataset"]==f"p{i}")
    proof = source(p,job["sha256"])
    details = [quality.verify(p,root,item) for item,root,_ in trial.cases(i)]
    return proof["lock"],job["sha256"],details


def tests(attempts,intervals,data):
    for r in trial.trial.controls.gate(attempts,intervals,trial.SIZES,True):
        subset = [v for v in data if v["taxa"]==r["taxa"] and v["block"]=="all"]
        native = [v for v in subset if v["endpoint"]=="native"]
        low = min(v["d_f1"] for v in subset)
        ok = low>=-.005 and all(mean(v["d_"+k] for v in native)>0 for k in ("recall","f1"))
        yield dict(**r,minimum_case_f1=low,qualified=ok and r["eligible"])


def run(dest):
    stamp = trial.lock()
    dest.mkdir()
    attempts,scores,origins,inputs,clock = [],[],[],{},{}
    with timed(clock,"verify"):
        with ProcessPoolExecutor(max_workers=task_cpus(),mp_context=multiprocessing.get_context("fork")) as pool:
            for i,(receipt,sha,details) in enumerate(pool.map(review,range(6))):
                if receipt!=stamp or len(details)!=8:
                    raise ValueError("Evaluation changed")
                inputs[str(i)] = sha
                for a,b,c in details:
                    attempts.append(a)
                    scores.extend(b)
                    origins.extend(c)
                print(i+1,len(attempts))
    with timed(clock,"summarize"):
        intervals = list(quality.audit.summarize(scores,attempts))
        gates = list(tests(attempts,intervals,scores))
        for stem,content in (("audit",attempts),("strata",scores),("origins",origins),
                              ("intervals",intervals),("gates",gates)):
            table(dest/(stem+".tsv"),content)
    write(dest/"verified.json",dict(dataset="transfer",clock=clock,job=os.environ["SLURM_JOB_ID"],
               code=digest(__file__),lock=stamp,inputs=inputs,files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1])
