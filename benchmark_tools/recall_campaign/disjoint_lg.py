"""R436/R437. Unchanged AB under LG+G4. No retries with a different rule."""
import os
from statistics import mean
import sys

from disjoint_errors import job,check,audit,verify
from common import HERE,REC,digest,read,timed,write
from panel import rows
from partial_review import source
from report import table

SEEDS = job.trial.controls.SEEDS


def eligible(values,keys):
    trial = {int(r["taxa"]):r for r in values}
    if len(values)!=len(keys) or set(trial)!=set(keys) or any(
        int(r["complete"])!=2*len(keys[n]) or str(r["qualified"])!="True" for n,r in trial.items()):
        raise ValueError("WAG gate not met")


def trigger():
    stamp, = rows(HERE/"R435_jobs.tsv")
    root = REC/"results/R435-transfer"
    result = source(root,stamp["sha256"])
    if result["lock"]!=job.lock() or result["code"]!=digest(verify.__code__.co_filename):
        raise ValueError("WAG proposal changed")
    eligible(list(rows(root/"gates.tsv")),check.panel.SEEDS)
    return (stamp["sha256"],result["lock"])


def cases(i):
    previous = REC/f"results/R410-p{i}"
    receipt, = (r for r in rows(HERE/"R410_jobs.tsv") if r["dataset"]==f"p{i}")
    data = source(previous,receipt["sha256"])
    for size in SEEDS:
        items,folder,sha = job.trial.inputs(size,i)
        if data["controls"][str(size)]!=sha:
            raise ValueError("Changed control")
        for record in items:
            yield folder,record,previous/record["parent"]


def infer(dest,i):
    gate,stamp = trigger()
    dest.mkdir()
    attempts,scores,clock = [],[],{}
    for root,item,prior in cases(i):
        name = item["parent"]
        path = root/name/"phy"
        ctl = read(path/"status.json")
        if ctl["status"]!="complete":
            raise ValueError("R367b controls changed")
        with timed(clock,name):
            output = job.predict(path,prior,dest/name)
            tag = check.tag(item)
            attempts.append(dict(**tag,status="complete",**output[-1]))
            scores.extend(dict(**tag,**v) for v in job.trial.previous.score(output,item,ctl))
    table(dest/"attempts.tsv",attempts)
    table(dest/"scores.tsv",scores)
    write(dest/"verified.json",dict(dataset=f"p{i}",clock=clock,job=os.environ["SLURM_JOB_ID"],lock=stamp,
          gate=gate,driver=digest(__file__),files={str(p.relative_to(dest)):digest(p)
            for p in dest.rglob("*") if p.is_file() and not p.is_symlink()}))


def gates(attempts,contrasts,scores):
    for r in job.trial.controls.gate(attempts,contrasts,SEEDS,True):
        subset = [v for v in scores if v["taxa"]==r["taxa"] and v["block"]=="all"]
        native = [v for v in subset if v["endpoint"]=="native"]
        low = min(v["d_f1"] for v in subset)
        ok = low>=-.005 and all(mean(v["d_"+k] for v in native)>0 for k in ("recall","f1"))
        yield dict(**r,minimum_case_f1=low,qualified=ok and r["eligible"])


def recheck(dest):
    gate,stamp = trigger()
    dest.mkdir()
    clock,inputs,attempts,scores,origins = {},{},[],[],[]
    for i in range(6):
        folder = REC/f"results/R436-p{i}"
        rec, = (v for v in rows(HERE/"R436_jobs.tsv") if v["dataset"]==f"p{i}")
        run = source(folder,rec["sha256"])
        if run["lock"]!=stamp or run["gate"]!=gate or run["driver"]!=digest(__file__):
            raise ValueError("Identity mismatch")
        inputs[str(i)] = rec["sha256"]
        with timed(clock,f"p{i}"):
            for root,item,_ in cases(i):
                a,b,c = verify(folder,root,item)
                attempts.append(a)
                scores.extend(b)
                origins.extend(c)
    intervals = list(audit.summarize(scores,attempts))
    summary = list(gates(attempts,intervals,scores))
    for stem,data in (("audit",attempts),("strata",scores),("intervals",intervals),
                      ("gates",summary),("origins",origins)):
        table(dest/(stem+".tsv"),data)
    write(dest/"verified.json",dict(dataset="transfer",job=os.environ["SLURM_JOB_ID"],clock=clock,
             lock=stamp,gate=gate,code=digest(__file__),inputs=inputs,files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    if len(sys.argv)==3:
        infer(REC/"results"/sys.argv[1],int(sys.argv[2]))
    else:
        recheck(REC/"results"/sys.argv[1])
