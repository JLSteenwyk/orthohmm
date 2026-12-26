"""Check every sub-combination to prevent compensation across components."""
from collections import defaultdict

from common import HERE,REC
from other_reports import collect
from panel import rows
from partial_review import source
from report import table
from spaced_report import branch
from widen_report import gates


def controls(label):
    if not label.startswith("AN_"):
        return []
    guard = label[3:]
    return ["A","N","AN",guard,"A_"+guard,"N_"+guard,label]


def constituents(label):
    return label.split("+")+[label] if "+" in label else [label]


def analyze(screen="R476",transfer="R477b",n=29,parts=controls):
    collect(transfer,["dev"],["attempts"])
    first, = rows(HERE/(screen+"_jobs.tsv"))
    second, = rows(HERE/(transfer+"_jobs.tsv"))
    evidence = source(REC/("results/"+screen+"-qfo"),first["sha256"])
    proof = source(REC/("results/"+transfer+"-dev"),second["sha256"])
    if screen=="R476":
        if evidence["source"]!=proof["model"]:
            raise ValueError("Inconsistent source")
    elif any(evidence[k]!=proof[k] for k in ("policy","method")):
        raise ValueError("Inconsistent nested policies")
    trials,sets,blocks = {},defaultdict(list),defaultdict(list)
    for row in rows(HERE/(screen+"_screen.tsv")):
        if row["experiment"] in trials:
            raise ValueError("Duplicate experiment")
        trials[row["experiment"]] = row
    stages = {}
    for row in rows(HERE/(transfer+"_attempts.tsv")):
        uid = tuple(row[k] for k in ("stage","condition","seed"))
        if uid in stages:
            raise ValueError("Duplicate attempt")
        stages[uid] = row["status"]=="complete"
    ready = {k for k,v in stages.items() if v}
    if len(ready)!=98 or len(stages)!=105:
        raise ValueError("Trial roster changed")
    for row in rows(HERE/(screen+"_scores.tsv")):
        k = row["experiment"]
        sets[k].append(row)
    passed = {}
    for k,part in sets.items():
        if len(part)!=3 or {v["endpoint"] for v in part}!={"VGNC","SwissTrees","TreeFam-A"}:
            raise ValueError("Incomplete tests")
        passed[k] = (trials[k]["point_gate"]=="True" and all(
             float(v["vs_selected_delta_"+m])>=0 for m in ("precision","recall","f1") for v in part))
    for row in rows(REC/("results/"+transfer+"-dev/cases.tsv")):
        blocks[row["experiment"]].append(row)
    if len(trials)!=n or trials.keys()!=blocks.keys() or sets.keys()!=trials.keys():
        raise ValueError("Incomplete policy")
    result,meta = [],{}
    for k,items in blocks.items():
        if (len(items)!=98 or {tuple(r[q] for q in ("stage","condition","seed")) for r in items}!=ready):
            raise ValueError("Missing simulations")
        by = defaultdict(list)
        for r in items:
            by[r["stage"],r["condition"]].append(r)
        for (s,c),samples in sorted(by.items()):
            result.append(dict(experiment=k,stage=s,condition=c,**branch(samples)))
        counts = gates(items)
        protect = min(counts[x] for x in ("min_P","min_R","min_F"))>=0
        meta[k] = dict(real=passed[k],**counts,protect=protect,low_cases=sum(
            float(r["d_precision"])<0 for r in items),extra_tp=sum(int(r["d_tp"]) for r in items),
            extra_fp=sum(int(r["d_fp"]) for r in items))
    decisions = []
    for name,m in meta.items():
        refs = parts(name)
        safe = bool(refs) and all(meta[arm]["protect"] and meta[arm]["real"] for arm in refs)
        row = trials[name]
        decisions.append(dict(experiment=name,d_mean=row["d_mean"],**m,all_parts=safe,
            advance=safe and m["transfer"] and row["advance"]=="True",selected=False))
    candidates = [r for r in decisions if r["advance"]]
    if candidates:
        def tie(row):
            if screen=="R476":
                return -row["min_P"]
            count, = {int(v["extra_pairs"]) for v in sets[row["experiment"]]}
            return count
        choice = min(candidates,key=lambda r:(-float(r["d_mean"]),tie(r),r["experiment"]))
        choice["selected"] = True
        print(choice)
    table(HERE/(transfer+"_conditions.tsv"),result)
    table(HERE/(transfer+"_decisions.tsv"),decisions)
    print(len(candidates),"pass")


if __name__=="__main__":
    analyze()
    analyze("R479","R480",83,constituents)
