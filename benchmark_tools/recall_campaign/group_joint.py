"""R876. Consequences of requiring one assignment to keep all three sets of correct calls."""
from collections import Counter
import os
from pathlib import Path
import shutil
import sys

import numpy as np
from common import HERE, REC, digest, frozen, task_cpus, write
import direct_qfo as d
from group_constraints import connected, cases
from group_feasibility import eligible, joined
from raw_rerun import tasks
from raw_score import Study, prediction, summary, sufficient
from raw_sources import roots
from report import table
from standalone_check import stamp
from validation_register import records


NAMES = ("VGNC","SwissTrees","TreeFam-A")


def load(panel,method,arm,path):
    file,parser,pin = prediction("qfo",method,arm,Path(path))
    if digest(file)!=pin:
        raise ValueError("Unexpected predictions")
    if parser=="named":
        memberships = {}
        for block in d.group_inventory(d.read_groups(file,parser),panel.owners,complete=True):
            if len(block)>1:
                ids = {panel.genes[p] for p in block}
                memberships.update(dict.fromkeys(ids,min(ids)))
        def called(pair):
            return joined(memberships,*pair)
        fp = len(eligible(panel,memberships))
    else:
        if parser not in ("native","pairs"):
            raise ValueError("Unknown format")
        ours = parser=="native"
        with file.open() as f:
            keys = np.fromiter(d.native(f,ours,panel.genes if ours else panel.accessions,panel.sp),np.int64)
        selected = d.restrict(keys,panel.selected)
        called = selected.__contains__
        fp = sum(1 for _ in d.eligible_errors(selected,panel.labels,panel.sp))
    return called,fp,pin


def decisions(positive,negative,hold,called):
    # 'negative' can be restricted to potentially forced pairs (VGNC).
    required = {p for p in positive if joined(hold,*p)}
    forced = {p for p in negative if joined(hold,*p)}
    keep = sum(called(p) for p in required)
    actual = sum(called(p) for p in forced)
    return dict(tp=keep,forced_negative=len(forced),additional_negative=len(forced)-actual,
                additional_positive=len(required)-keep,negative_already_called=actual)


def outcomes(panel,base,references,method,arm,path):
    called,fp,pin = load(panel,method,arm,path)
    seen,find = {},{}
    masks = Counter()
    for i,name in enumerate(NAMES):
        data = [p for m,_,_,g,_ in references if m==name for p in g if called(p)]
        seen[name] = set(data)
        find[name] = len(data)
        for p in seen[name]:
            masks[p] += 1<<i
    for i,name in enumerate(NAMES):
        units = [k for k in references if k[0]==name]
        true = [g for _,_,_,g,_ in units]
        all_pos = [len(yes & seen[name]) for yes in true]
        ref, = records("R827_scores",configuration=method,arm=arm,endpoint=name)
        truth = [(tp,fp if name=="VGNC" else sum(called(p) for p in neg),n-tp,1.)
                 for tp,(_,_,n,_,neg) in zip(all_pos,units,strict=True)]
        if (sufficient(truth)!=ref["counts_sha"] or sum(all_pos)!=find[name] or pin!=ref["prediction"]
                or any(str(v)!=ref[k] for k,v in summary(name,truth).items())):
            raise ValueError("Prior scores changed")
        # Vary only positive paths preserved, never observed decisions or labels.
        for k in range(1,8):
            if not k & (1<<i):
                continue
            hold = connected(p for p,mask in masks.items() if mask & k)
            for j,(_,unit,n,positives,negatives) in enumerate(units):
                result = decisions(positives,base if name=="VGNC" else negatives,hold,called)
                if result["tp"]!=truth[j][0] or (method=="OrthoHMM2-Seq" and
                        (result["additional_positive"] or result["additional_negative"])):
                    raise ValueError("Lost positive or nonpartition")
                yield dict(configuration=method,arm=arm,endpoint=name,unit=unit,mask=k,
                           preserved=sum(bool(mask & k) for mask in masks.values()),
                           fp=truth[j][1],fn=truth[j][2],**result)


def run(label):
    if task_cpus()!=1 or shutil.disk_usage(REC).free<220*2**30:
        raise ValueError("Resources")
    dest = REC/"results"/label
    dest.mkdir()
    study = Study("qfo",frozen("qfo","seq")/"input",roots()["qfo"])
    refs = list(cases(study.qfo))
    whole = connected({p for _,_,_,yes,_ in refs for p in yes})
    base = eligible(study.qfo,whole)
    row, = records("R874_profiles",rule="all",protect="0",endpoint="VGNC")
    if len(base)!=int(row["fp"]):
        raise ValueError("Different reference links")
    data = []
    for method,arm,path in tasks("qfo"):
        data.extend(outcomes(study.qfo,base,refs,method,arm,path))
        print(method,arm,len(data),flush=True)
        table(dest/"links.tsv",data)
    if len(data)!=12*4*20:
        raise ValueError("Incomplete comparisons")
    write(dest/"verified.json",dict(job=os.environ["SLURM_JOB_ID"],dataset="qfo",
          source=digest(__file__),inputs=study.input_sha,references=stamp(study.manifest),
          ledger=digest(HERE/"R827_scores.tsv"),files={"links.tsv":digest(dest/"links.tsv")}))


if __name__=="__main__":
    run(sys.argv[1])
