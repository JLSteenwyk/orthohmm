"""R312. Paired scoring of one-hop terminal joins. No selection on real or confirmation sets."""
from collections import defaultdict
import os
import sys

import numpy as np

import terminal_decisions as policy
import terminal_evidence as experiment
from terminal_evidence import source,model
from fragment_space import segments
from common import REC,read,write,digest,timed
from reference import contains
from report import table

PARENT = REC/"results/R311-dev"
MODES = ("seq","phy")
N = 88


def responses(name,context,mode,g,sp,lengths,h,truth,affected,prior,z):
    control = source.trial.summary(prior,truth)
    incident = truth[affected]
    n = len(incident)
    original = contains(prior,incident)
    condition,seed = name.rsplit("_",1)
    if not n or not np.array_equal(g[z["q"]],z["src"]) or not np.array_equal(lengths[z["q"]],z["ql"]):
        raise ValueError("Different gene order")
    outcomes = []
    for label,u,v in policy.proposals(g,sp,lengths,h,mode,z):
        revised,extra = policy.apply(g,sp,prior,u,v)
        calls = np.sort(np.r_[prior,extra])
        if mode=="seq" and not np.array_equal(calls,source.trial.closure(revised,sp)):
            raise ValueError("Not a sequence partition")
        score = source.trial.summary(calls,truth)
        hit = contains(extra,incident)
        if (original&hit).any() or score["tp"]<control["tp"] or score["fp"]<control["fp"]:
            raise ValueError("Unexpected removal")
        outcomes.append(dict(experiment=label,condition=condition,seed=int(seed),context=context,mode=mode,
             joins=len(u),added=len(extra),**score,**{"d_"+k:score[k]-control[k] for k in score},
             original_affected=int(original.sum()),additional_affected=int(hit.sum()),
             affected=n,d_affected=int(hit.sum())/n))
    if len({r["experiment"] for r in outcomes})!=N or len(outcomes)!=N:
        raise ValueError("Different treatment count")
    return outcomes


def evaluate(root,inputs,mask,expected):
    outcomes = []
    for context,prepared in inputs.items():
        _,names,sp,lengths,h,arms,truth,_ = source.observation(root,prepared,context)
        affected = segments(names,mask,truth)!="neither"
        for mode,(g,prior) in arms.items():
            key = f"{root.name}_{context}_{mode}.npz"
            if digest(PARENT/key)!=expected.pop(key):
                raise ValueError("Changed score data")
            with np.load(PARENT/key) as handle:
                z = dict(handle)
            outcomes.extend(responses(root.name,context,mode,g,sp,lengths,h,truth,affected,prior,z))
    return outcomes


def gate(results):
    by_case,by_arm = defaultdict(list),defaultdict(list)
    for row in results:
        k = row["experiment"],row["mode"],row["condition"],row["context"]
        by_case[k].append(row)
    groups = []
    for (tag,mode,condition,context),cases in sorted(by_case.items()):
        expected = 9 if (mode,condition)==("phy","divergent") else 10
        if len(cases)!=expected or len({r["seed"] for r in cases})!=expected:
            raise ValueError("Unmatched or missing history")
        stats = {k:float(np.mean([r[k] for r in cases])) for k in (
                "precision","recall","f1","d_precision","d_recall","d_f1","d_affected")}
        counts = {k:sum(r[k] for r in cases) for k in ("joins","added","d_tp","d_fp","additional_affected")}
        passed = stats["d_precision"]>=0 and stats["d_f1"]>=0
        hit = stats["d_affected"]>=.02 if (condition,context)==("divergent","censored") else True
        group = dict(experiment=tag,mode=mode,condition=condition,context=context,
                     attempted=10,complete=expected,**stats,**counts,protected=passed,sensitive=hit)
        groups.append(group)
        by_arm[tag,mode].append(group)
    policies = []
    for (tag,mode),data in sorted(by_arm.items()):
        if len(data)!=4:
            raise ValueError("Missing context")
        target, = [v for v in data if v["condition"]=="divergent" and v["context"]=="censored"]
        policies.append(dict(experiment=tag,mode=mode,advance=all(v["protected"] and v["sensitive"] for v in data),
               protected=all(v["protected"] for v in data),min_d_precision=min(v["d_precision"] for v in data),
               min_d_f1=min(v["d_f1"] for v in data),d_affected=target["d_affected"],
               d_precision=target["d_precision"],d_recall=target["d_recall"],d_f1=target["d_f1"],
               tp=target["d_tp"],fp=target["d_fp"],corrected=target["additional_affected"]))
    return groups,policies


def run(dest):
    dest.mkdir()
    parent = read(PARENT/"verified.json")
    if (parent["method"]!=digest(model.__file__) or parent["driver"]!=digest(experiment.__file__)
            or parent["inputs"]!=digest(source.__file__) or parent["dataset"]!="dev"):
        raise ValueError("Different R311")
    expected = {k:v for k,v in parent["files"].items() if k.endswith(".npz")}
    scores,clock = [],{}
    for root,inputs,mask in source.cases():
        with timed(clock,root.name):
            scores.extend(evaluate(root,inputs,mask,expected))
    if expected or len(scores)!=78*N:
        raise ValueError("Incomplete test")
    summary,policies = gate(scores)
    if len(policies)!=2*N:
        raise ValueError("Missing tests")
    table(dest/"scores.tsv",scores)
    table(dest/"summary.tsv",summary)
    table(dest/"screen.tsv",policies)
    write(dest/"verified.json",dict(job=os.environ["SLURM_JOB_ID"],dataset="dev",clock=clock,
          parent=digest(PARENT/"verified.json"),method=digest(policy.__file__),driver=digest(__file__),
          files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1])
