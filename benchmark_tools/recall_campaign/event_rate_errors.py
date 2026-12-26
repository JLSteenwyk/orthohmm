"""R429c. Attribute frozen R429b additions to original-tree vs weak-split calls."""
from collections import Counter
import os
import sys

import numpy as np

import event_rate_transfer as study
from complement_errors import classify
from common import HERE,REC,WORKING,digest,read,timed,write
from panel import rows
from partial_review import source
from report import table


def classify_routes(extra,original,resolved,expected):
    a,b = np.isin(extra,original),np.isin(extra,resolved)
    if np.any(a==b) or int(b.sum())!=expected:
        raise ValueError("Ambiguous attribution")
    return dict(A=extra[a],D=extra[b])


def case(item,parent,root,prior):
    name = item["parent"]
    record, = (r for r in rows(parent/"scores.tsv") if r["case"]==name and r["endpoint"]=="native")
    with np.load(parent/name/"projection.npz") as z,np.load(prior/name/"projection.npz") as old:
        added = z["extra"]
        j = prior/name/"calls.npz"
        original = np.load(j)["pairs"] if j.exists() else np.empty(0,np.int64)
        channels = classify_routes(added,original,old["parsimony"],int(record["used_d"]))
    events = study.audit.panel.ROOT/str(item["seed"])/"histories.json"
    if digest(events)!=item["history"] or digest(item["truth"])!=item["truth_sha256"]:
        raise ValueError("Changed genealogy")
    truth = set(map(tuple,read(item["truth"])["ortholog_pairs"]))
    origins = {g:(ev["index"],*v) for ev in read(events) for g,v in ev["origins"].items()}
    names = (root/name/"phy/out"/WORKING/"high_sensitivity_checkpoint/gene_names.txt").read_text().splitlines()
    if set(names)!=set(origins):
        raise ValueError("Wrong labels")
    scores = []
    for method,keys in channels.items():
        counts,errors = Counter(),Counter()
        for i,j in zip(*np.divmod(keys,len(names)),strict=True):
            a,b = names[i],names[j]
            event,right = classify(origins[a],origins[b])
            if right!=(tuple(sorted((a,b))) in truth):
                raise ValueError("Origin mismatch")
            counts[event] += 1
            if not right:
                errors[origins[a][0]] += 1
        scores.append(dict(**study.audit.tag(item),method=method,tp=len(keys)-sum(errors.values()),
               fp=sum(errors.values()),error_parents=len(errors),max_parent_error=max(errors.values(),default=0),
               **{k:counts[k] for k in ("between","ancient","ordinary","same_track","outgroup","different_track")}))
    if any(sum(r[k] for r in scores)!=int(record["d_"+k]) for k in ("tp","fp")):
        raise ValueError("Counts not replicated")
    return scores


def run(dest):
    parent = REC/"results/R429b-transfer"
    stamp, = rows(HERE/"R429b_jobs.tsv")
    receipt = source(parent,stamp["sha256"])
    if receipt["lock"]!=study.lock():
        raise ValueError("Decision not matched")
    dest.mkdir()
    clock,scores = {},[]
    with timed(clock,"attribute"):
        for i in range(6):
            prior = REC/f"results/R410-p{i}"
            meta = source(prior,receipt["inputs"][str(i)])
            for taxa in study.audit.panel.SEEDS:
                items,root,sha = study.trial.inputs(taxa,i)
                if meta["controls"][str(taxa)]!=sha:
                    raise ValueError("Different controls")
                for item in items:
                    scores.extend(case(item,parent,root,prior))
    if len(scores)!=48:
        raise ValueError("Incomplete panel")
    table(dest/"attribution.tsv",scores)
    write(dest/"verified.json",dict(dataset="transfer",clock=clock,job=os.environ["SLURM_JOB_ID"],
          source=digest(__file__),record=stamp["sha256"],files={"attribution.tsv":digest(dest/"attribution.tsv")}))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1])
