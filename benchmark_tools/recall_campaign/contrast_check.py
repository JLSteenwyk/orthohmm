"""R448. Independent matched history and native/group readback for the JTT challenge."""
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
import multiprocessing
import os
from statistics import mean
import sys

import contrast_controls as stage
from common import HERE,REC,digest,read,task_cpus,timed,write
from panel import rows
from partial_review import source
from report import table

review = stage.design.review.quality
SEEDS = stage.design.SEEDS


def shard(args):
    size,i = args
    label = f"x{size}p{i}"
    path = REC/f"results/R447-{label}"
    cases,stamp = stage.inputs(size,i)
    stored = source(path)
    if (stored["source"]!=stamp or stored["code"]!=digest(stage.__file__) or
            stored["dataset"]!=label or len(set(stored["cores"]))!=4):
        raise ValueError("Shard mismatch")
    details = []
    for item in cases:
        key = item["parent"]
        root = path/key/"phy"
        status = read(root/"status.json")
        report, = (r for r in rows(path/"attempts.tsv") if r["case"]==key)
        if any(digest(root/f)!=report[k] for k,f in
               [("sha","status.json"),("log","native.log"),("command","command.json")]):
            raise ValueError("Control evidence changed")
        if status["status"]!="complete":
            signature,native = review.audit.audit(root,"phy",status,stage.sim_cli.case_inputs(item,"bursts"))
            if native is not None or signature["status"]!=report["status"]:
                raise ValueError("Invalid failure")
            details.append((dict(**review.check.tag(item),active=False,status=status["status"]),[],[]))
        else:
            details.append(review.verify(path,path,item))
    return label,digest(path/"verified.json"),stored["choice"],details


def balanced(records):
    counts = Counter((r["taxa"],r["seed"]) for r in records if r["status"]=="complete")
    if not all(v<=2 for v in counts.values()):
        raise ValueError("Duplicated history")
    for row in records:
        if row["status"]=="complete" and counts[row["taxa"],row["seed"]]!=2:
            yield dict(row,status="unpaired",active=False)
        else:
            yield row.copy()


def evaluate(attempts,scores):
    matched = list(balanced(attempts))
    subjects = {r["case"] for r in matched if r["status"]=="complete"}
    eligible = [v for v in scores if v["case"] in subjects]
    results,gates = [],[]
    for size,seeds in SEEDS.items():
        treatment = [r for r in matched if r["taxa"]==size]
        if len(treatment)!=12 or any({q["seed"] for q in treatment if q["condition"]==condition}!=set(seeds)
                                    for condition in stage.design.panel.RATES):
            raise ValueError("Missing histories")
        supported = [r for r in treatment if r["status"]=="complete"]
        active = len({r["seed"] for r in supported if r["active"]})
        if len(supported)<8:
            gates.append(dict(taxa=size,complete=len(supported),pairs=len(supported)//2,active=active,
                              eligible=False,qualified=False,reason="not enough paired controls"))
            continue
        subset = [v for v in eligible if v["taxa"]==size]
        contrasts = list(review.audit.summarize(subset,treatment))
        results.extend(contrasts)
        check, = stage.trial.controls.gate(treatment,contrasts,{size:seeds},True)
        whole = [v for v in subset if v["block"]=="all"]
        native = [v for v in whole if v["endpoint"]=="native"]
        low = min(v["d_f1"] for v in whole)
        ok = low>=-.005 and all(mean(v["d_"+k] for v in native)>0 for k in ("recall","f1"))
        gates.append(dict(**check,minimum_case_f1=low,qualified=ok and check["eligible"],reason="complete"))
    return matched,results,gates


def run(dest):
    seal = stage.choice.lock()
    dest.mkdir()
    clock,inputs,attempts,scores,origins = {},{},[],[],[]
    with timed(clock,"audit"):
        with ProcessPoolExecutor(max_workers=task_cpus(),mp_context=multiprocessing.get_context("fork")) as pool:
            for label,sha,policy,parts in pool.map(shard,[(n,i) for n in SEEDS for i in range(6)]):
                if seal!=policy or len(parts)!=2:
                    raise ValueError("Protocol difference")
                inputs[label] = sha
                for a,b,c in parts:
                    attempts.append(a)
                    scores.extend(b)
                    origins.extend(c)
                print(label,len(attempts),flush=True)
    with timed(clock,"effects"):
        matched,intervals,gates = evaluate(attempts,scores)
        for stem,items in (("audit",attempts),("matched",matched),("strata",scores),("origins",origins),
                           ("intervals",intervals),("gates",gates)):
            if items:
                table(dest/(stem+".tsv"),items)
    write(dest/"verified.json",dict(dataset="transfer",clock=clock,job=os.environ["SLURM_JOB_ID"],inputs=inputs,
           code=digest(__file__),choice=seal,files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1])
