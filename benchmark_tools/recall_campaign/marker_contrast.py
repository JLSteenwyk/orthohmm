"""R291b. Audit native conditional decisions, preserve unscored attempts."""
import os
import sys

import numpy as np

import marker_confirm as cli
from marker_panel import CONDITIONS,design
from common import REC,read,write,digest,timed
from panel import rows
from report import table
from screen_report import cost

METRICS = ("precision","recall","f1")


def compare(path,derived):
    recorded = list(rows(path))
    if len(derived)!=len(recorded):
        raise ValueError("Missing rows")
    for row,expected in zip(recorded,derived):
        if any(row[k]!=("NA" if v is None else str(v)) for k,v in expected.items()):
            raise ValueError("Results differ")


def readback(size,index,sha):
    label = f"x{size}p{index}"
    batch = REC/f"results/R291-{label}"
    signed = batch/"verified.json"
    proof = read(signed)
    if proof["dataset"]!=label or any(digest(batch/k)!=v for k,v in proof["files"].items()):
        raise ValueError("Batch changed")
    meta = read(batch/"inputs.json")
    if (meta["identity"]!=sha or meta["job"]!=proof["job"] or meta["index"]!=index
            or meta["size"]!=size or len(set(meta["cpus"]))!=4 or meta["source"]!=digest(cli.__file__)
            or meta["audit"]!=digest(sys.modules[cli.audit.__module__].__file__)):
        raise ValueError("Changed inference code or configuration")
    attempts,scores,receipts = [],[],{}
    for item in cli.cases(size,index,sha):
        prepared = cli.sim_cli.case_inputs(item,design(size)[0].name)
        row,arms,receipts[item["parent"]] = cli.outcome(batch,item,size,prepared)
        attempts.append(row)
        scores.extend(arms)
    if read(batch/"checks.json")!=receipts:
        raise ValueError("Changed results")
    compare(batch/"attempts.tsv",attempts)
    compare(batch/"scores.tsv",scores)
    return attempts,scores,dict(batch=label,**cost(signed))


def interval(v,rng):
    v = np.asarray(v,float)
    if not len(v):
        return {}
    out = dict(mean=float(v.mean()),minimum=float(v.min()),maximum=float(v.max()),
               below_zero=int((v<0).sum()),above_zero=int((v>0).sum()))
    if len(v)>=2:
        draws = rng.integers(len(v),size=(20000,len(v)))
        lo,hi = np.quantile(v[draws].mean(axis=1),(.025,.975))
        out.update(lo=float(lo),hi=float(hi))
    return out


def evaluate(group,arms,rng):
    if len({r["seed"] for r in group})!=len(group):
        raise ValueError("Duplicated histories")
    strict = sum(r["conclusion"]=="strict" for r in group)
    rescue = [r for r in group if r["conclusion"]=="rescue"]
    n = len(group)
    metrics = dict(attempted=n,strict=strict,eligible=sum(r["eligible"] for r in group),
                   recovered=len(rescue),abstain=n-strict-len(rescue),coverage_before=strict/n,
                   coverage_after=(strict+len(rescue))/n)
    changes = []
    for role in ("strict","rescue"):
        complete = [r for r in group if r["conclusion"]==role]
        for key in (*("d_"+k for k in METRICS),"split_recall","clade_recall"):
            values = [r[key] for r in complete]
            changes.append(dict(role=role,metric=key,n=len(values),**interval(values,rng)))
        if role=="strict":
            continue
        if not complete:
            metrics.update(result="unknown")
            continue
        passing = all(r["topology_gate"] for r in complete)
        metrics.update(min_split_recall=min(r["split_recall"] for r in complete))
        for k in METRICS:
            values = [r["d_"+k] for r in complete]
            metrics["mean_d_"+k] = float(np.mean(values))
            baseline = [arms[r["case"],"sequence"][k] for r in group if r["strict"]!="complete"]
            absent = [arms[r["case"],"sequence"][k] for r in group if r["conclusion"] not in ("strict","rescue")]
            metrics["lower_d_"+k] = (sum(values)-sum(absent))/len(baseline)
            metrics["upper_d_"+k] = (sum(values)-sum(absent)+len(absent))/len(baseline)
            if k!="recall" and metrics["mean_d_"+k]<0:
                passing = False
        metrics["result"] = "conditional_pass" if passing else "fail"
    return metrics,changes


def summarize(inputs,arms,sizes):
    calls = {(r["case"],r["role"]):r for r in arms}
    if len(calls)!=len(arms):
        raise ValueError("Duplicate prediction")
    summary,intervals = [],[]
    rng = np.random.default_rng(61125)
    for size in sizes:
        for condition in CONDITIONS:
            group = [r for r in inputs if r["taxa"]==size and r["condition"]==condition]
            if len(group)!=10 or {r["seed"] for r in group}!=set(design(size)[1]):
                raise ValueError("Missing attempts")
            metrics,changes = evaluate(group,calls,rng)
            prefix = dict(taxa=size,condition=condition)
            summary.append(dict(**prefix,**metrics))
            intervals.extend(dict(**prefix,**row) for row in changes)
    return summary,intervals


def run(dest,shas):
    cli.validate()
    dest.mkdir()
    attempts,scores,jobs,clock = [],[],[],{}
    generation = []
    for size,sha in zip((32,64),shas,strict=True):
        root,seeds = design(size)
        pin = read(root/"target.json")
        generation.append(dict(taxa=size,first=seeds[0],last=seeds[-1],manifest=pin["manifest"],
                               record=pin["record"],**cost(root/"target.json")))
        for index in range(cli.SHARDS):
            with timed(clock,f"{size}_{index}"):
                a,b,c = readback(size,index,sha)
                attempts.extend(a)
                scores.extend(b)
                jobs.append(c)
    summary,intervals = summarize(attempts,scores,(32,64))
    for name,data in (("attempts",attempts),("scores",scores),("resources",jobs),
                      ("summary",summary),("intervals",intervals),("generation",generation)):
        table(dest/(name+".tsv"),data)
    write(dest/"verified.json",dict(job=os.environ["SLURM_JOB_ID"],dataset="stress",clock=clock,
          source=digest(__file__),parents=shas,files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1],sys.argv[2:])
