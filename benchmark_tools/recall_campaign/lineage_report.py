"""Describe active joins by copy structure, not just the number of votes."""
from collections import defaultdict
import argparse

from common import HERE, REC, digest, read
from followup import report
from other_reports import collect
from panel import rows
from report import table
from spaced_report import branch


def simulations(label):
    collect(label,["dev"],[])
    path=REC/f"results/{label}-dev"
    groups=defaultdict(list)
    totals=[]
    info=read(path/"verified.json")
    for file in ("cases.tsv","bridges.tsv"):
        if digest(path/file)!=info["files"][file]:
            raise ValueError("Input digest")
    for r in rows(path/"cases.tsv"):
        groups[r["experiment"],r["stage"]].append(r)
    if len(groups)!=90:
        raise ValueError("Expected 45 tests in two stages")
    for (name,stage),data in groups.items():
        conditions=sorted({r["condition"] for r in data})
        if len(conditions)!=7 or len({(r["condition"],r["seed"]) for r in data})!=(
              67 if stage=="dev" else 31):
            raise ValueError("Missing or repeated cases")
        counts=branch(data)
        parts=[branch([r for r in data if r["condition"]==k]) for k in conditions]
        lowest=min(r["d_f1"] for r in parts)
        losses=[k for k,r in zip(conditions,parts) if r["d_precision"]<0]
        totals.append(dict(experiment=name,stage=stage,**counts,worst_df=lowest,
             precision_losses=";".join(losses) or "none",
             point_gate=counts["d_precision"]>=0 and lowest>=-.005 and counts["tp_added"]>0))
    table(HERE/f"{label}_summary.tsv",totals)
    stratified=defaultdict(list)
    for r in rows(path/"bridges.tsv"):
        for feature in ("sister","dup_sources","hidden","absent","conflict","paralogs","unanchored"):
            v=int(r[feature])
            code=v if feature=="dup_sources" else int(v>0)
            stratified[r["base"],r["stage"],feature,code].append(r)
    detail=[]
    for (test,stage,feature,code),data in sorted(stratified.items()):
        detail.append(dict(base=test,stage=stage,feature=feature,group=code,joins=len(data),
                          with_fp=sum(int(r["fp"])>0 for r in data),
                          tp=sum(int(r["tp"]) for r in data),fp=sum(int(r["fp"]) for r in data)))
    table(HERE/f"{label}_strata.tsv",detail)
    return totals


def compare(label,totals):
    report(label,["ob","three","qfo"])
    final=[]
    for row in rows(HERE/f"{label}_screen.tsv"):
        tests=[r for r in totals if r["experiment"]==row["experiment"]]
        if len(tests)!=2:
            raise ValueError("Missing pair")
        review=all(r["point_gate"] for r in tests) and row["advance"]=="True"
        final.append(dict(experiment=row["experiment"],five_f1=row["mean_F1"],d_mean=row["d_mean"],
                    gates=row["point_gate"],sim_gate=all(r["point_gate"] for r in tests),
                    review=review,**{r["stage"]+"_dp":r["d_precision"] for r in tests}))
    table(HERE/f"{label}_decisions.tsv",final)


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--simulations-only",action="store_true")
    args=p.parse_args()
    data=simulations("R188")
    if not args.simulations_only:
        compare("R189",data)
