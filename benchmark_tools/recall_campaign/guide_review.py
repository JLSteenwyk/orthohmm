"""R361. Audit all guided outcomes, comparing matched Seq and prior masked guide calls."""
from collections import defaultdict
import os
import sys

import numpy as np
import guide_calls as replay
from common import HERE,REC,PHY,digest,read,timed,write
from marker_contrast import interval
from panel import rows
from partial_review import source
from report import table
from screen_report import cost
from spaced_review import counts

METRICS = ("precision","recall","f1")
COHORTS = ("sequence","rescue")


def changes(base,after,correct):
    before,now = counts(base,correct),counts(after,correct)
    gained,lost = after-base,base-after
    diff = {f"d_{k}":now[k]-before[k] for k in now}
    result = dict(new_tp=len(gained&correct),new_fp=len(gained-correct),
                  lost_tp=len(lost&correct),removed_fp=len(lost-correct))
    if result["new_tp"]-result["lost_tp"]!=diff["d_tp"] or result["new_fp"]-result["removed_fp"]!=diff["d_fp"]:
        raise ValueError("Change identity")
    return dict(**now,**diff,**result)


def verify(path,mode,prepared):
    result = read(path/"status.json")
    if result["status"]!="complete":
        raise ValueError("Unscored result")
    meta,pairs = replay.cli.audit(path,mode,result,prepared)
    if not pairs or len(pairs)!=result["predicted_pairs"]:
        raise ValueError("Wrong denominator")
    return meta["hits"],pairs,result


def audit(r,estimate,folder,row):
    case = r["case"]
    original,prepared = replay.controls(r)
    current = folder/case
    target = {tuple(sorted(p)) for p in prepared[1]["ortholog_pairs"]}
    if len(target)!=prepared[1]["ortholog_pair_count"]:
        raise ValueError("Nonunique truth")
    replay.verify(r,estimate,current,original)
    hits,now,value = verify(current,"phy",prepared)
    if (row["tree"]!=r["estimated_tree"] or row["source"]!=replay.SOURCE or
        any(row[k]!=str(value[k]) for k in (*METRICS,"tp","fp","fn","mode","case"))):
        raise ValueError("Score readback")
    for role in COHORTS:
        root = original.parent.parent/role/case
        if not root.exists() and role=="rescue":
            continue
        evidence,before,prior = verify(root,"seq" if role=="sequence" else "phy",prepared)
        if hits!=evidence:
            raise ValueError("Changed similarity hits")
        delta = changes(before,now,target)
        for k in (*METRICS,"tp","fp","fn"):
            if abs(delta[k]-value[k])>1e-14 or abs(delta[k]-delta["d_"+k]-prior[k])>1e-14:
                raise ValueError("Different pair accounting")
        yield dict(case=case,taxa=int(r["taxa"]),seed=r["seed"],condition=r["condition"],
              baseline=role,split_recall=r["split_recall"],clade_recall=r["clade_recall"],
              guide_coverage=value["coverage"],baseline_coverage=prior["coverage"],**delta)


def summarize(scores):
    groups = defaultdict(list)
    for r in scores:
        groups[r["taxa"],r["condition"],r["baseline"]].append(r)
    rng = np.random.default_rng(61125)
    for (taxa,condition,baseline),values in sorted(groups.items()):
        if len({r["seed"] for r in values})!=len(values):
            raise ValueError("Repeated history")
        good = all(np.mean([r["d_"+k] for r in values])>=0 for k in METRICS)
        for k in METRICS:
            delta = [r["d_"+k] for r in values]
            original = [r[k]-d for r,d in zip(values,delta,strict=True)]
            yield dict(taxa=taxa,condition=condition,baseline=baseline,seeds=len(values),
                       metric=k,previous=np.mean(original),candidate=np.mean([r[k] for r in values]),
                       **interval(delta,rng),passes=good)


def run(dest,label="R360"):
    cases = replay.lock()
    dest.mkdir()
    jobs,scores,clock = [],[],{}
    for i in range(replay.SHARDS):
        folder = REC/f"results/{label}-p{i}"
        proof = source(folder)
        if (proof["source"]!=digest(replay.__file__) or proof["child"]!=digest(HERE/"guide_child.py")
                or len(set(proof["cpu"]))!=4 or proof["index"]!=i):
            raise ValueError("Changed analysis")
        jobs.append(dict(shard=i,**cost(folder/"verified.json")))
        recorded = {r["case"]:r for r in rows(folder/"attempts.tsv")}
        for row,tree in cases[i::replay.SHARDS]:
            key = row["case"]
            with timed(clock,key):
                scores.extend(audit(row,tree,folder,recorded.pop(key)))
        if recorded:
            raise ValueError("Unexpected case")
    known = list(rows(replay.estimate.PRIOR/"attempts.tsv"))
    for role in COHORTS:
        expected = {r["case"] for r in known if r["strict"]!="complete" and
                    (role=="sequence" or r["conclusion"]=="rescue")}
        actual = [r["case"] for r in scores if r["baseline"]==role]
        if len(actual)!=len(expected) or set(actual)!=expected:
            raise ValueError("Missing transfer pair")
    if len(known)!=40 or len(scores)!=52:
        raise ValueError("Unexpected exposure")
    table(dest/"resources.tsv",jobs)
    table(dest/"scores.tsv",scores)
    table(dest/"intervals.tsv",list(summarize(scores)))
    write(dest/"verified.json",dict(dataset="stress",job=os.environ["SLURM_JOB_ID"],clock=clock,
          code=digest(__file__),files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1],*sys.argv[2:])
