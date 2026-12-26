"""R459/R463. Independent validation of A+L group and pair effects by history."""
from concurrent.futures import ProcessPoolExecutor
import multiprocessing
import os
import sys

import numpy as np

import lineage_transfer as selected
import contrast_review as comparison
import contrast_check as challenge
from common import HERE,REC,WORKING,digest,read,write,timed,task_cpus
from panel import rows
from partial_review import source
from report import table

quality = comparison.quality


def tiers(path,folder,item):
    # Independently split newly selected pairs by the source of support.
    case = item["parent"]
    p = folder/case/"phy"
    names = (p/"out"/WORKING/"high_sensitivity_checkpoint"/"gene_names.txt").read_text().splitlines()
    ids = {v:i for i,v in enumerate(names)}
    truth = read(item["truth"])
    history = read(quality.panel.ROOT/str(item["seed"])/"histories.json")
    origins = {k:(event["index"],*v) for event in history for k,v in event["origins"].items()}
    goal = {tuple(sorted((ids[x],ids[y]))) for x,y in truth["ortholog_pairs"]}
    with np.load(path/case/"projection.npz") as data:
        extra = quality.from_encoded(data["extra"],len(names))
        lineage = quality.from_encoded(data["lineage"],len(names))
    if not lineage<=extra:
        raise ValueError("Not an added relationship")
    tag = quality.check.tag(item)
    return [dict(**tag,**v) for v in quality.classify_channels(
             dict(A=extra-lineage,L=lineage),goal,names,origins)]


def shard(params):
    i,jtt = params
    label = "R462" if jtt else "R458"
    path = REC/f"results/{label}-p{i}"
    job, = (r for r in rows(HERE/(label+"_jobs.tsv")) if r["dataset"]==f"p{i}")
    proof = source(path,job["sha256"])
    if proof["jtt"]!=jtt:
        raise ValueError("Wrong history")
    values = []
    for item,folder,_ in selected.cases(i,jtt):
        record, = (r for r in rows(path/"attempts.tsv") if r["case"]==item["parent"])
        if record["status"]!="complete":
            baseline = read(folder/item["parent"]/"phy/status.json")
            if baseline["status"]!=record["status"] or not jtt or (path/item["parent"]).exists():
                raise ValueError("Failed history mismatch")
            values.append((dict(**quality.check.tag(item),active=False,status=record["status"]),[],[]))
            continue
        a,b,c = quality.verify(path,folder,item)
        origins = tiers(path,folder,item)
        for key in ("tp","fp","different_track","between","ancient","same_track","ordinary","outgroup"):
            if sum(r[key] for r in c)!=sum(r[key] for r in origins):
                raise ValueError("Inconsistent attribution")
        if origins[1]["tp"]+origins[1]["fp"]!=int(record["lineage"]):
            raise ValueError("Lineage count differs")
        values.append((a,b,origins))
    return i,job["sha256"],proof["choice"],values


def run(dest,jtt):
    seal = selected.lock()
    dest.mkdir()
    clock,attempts,scores,origins,inputs = {},[],[],[],{}
    with timed(clock,"verify"):
        with ProcessPoolExecutor(max_workers=task_cpus(),mp_context=multiprocessing.get_context("fork")) as pool:
            for i,sha,stamp,parts in pool.map(shard,[(i,jtt) for i in range(6)]):
                if stamp!=seal or len(parts)!=(4 if jtt else 8):
                    raise ValueError("Unverified transfer")
                inputs[str(i)] = sha
                for a,b,c in parts:
                    attempts.append(a)
                    scores.extend(b)
                    origins.extend(c)
                print(i,len(attempts),flush=True)
    with timed(clock,"evaluate"):
        if jtt:
            matched,intervals,gates = challenge.evaluate(attempts,scores)
        else:
            matched = attempts
            intervals = list(quality.audit.summarize(scores,attempts))
            gates = list(comparison.tests(attempts,intervals,scores))
        for name,data in (("audit",attempts),("matched",matched),("strata",scores),("origins",origins),
                          ("intervals",intervals),("gates",gates)):
            if data:
                table(dest/(name+".tsv"),data)
    write(dest/"verified.json",dict(dataset="transfer",clock=clock,job=os.environ["SLURM_JOB_ID"],
          choice=seal,code=digest(__file__),inputs=inputs,jtt=jtt,
          files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1],sys.argv[2]=="jtt")
