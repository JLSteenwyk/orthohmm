"""R198 audit: recover every added pair and evaluate the locked challenge criteria."""
import sys
from itertools import combinations

import numpy as np

from common import HERE, REC, WORKING, digest, read, equivalent, labels, read_groups
from panel import rows
from report import table
from screen_report import cost
from stress_report import paired, CONDITIONS
from stress_spaced import ROOT, CHOICE, SEEDS


def partition(g,sp):
    groups={}
    for i,k in enumerate(g):
        groups.setdefault(k,[]).append(i)
    return {(i,j) for family in groups.values() for i,j in combinations(family,2) if sp[i]!=sp[j]}


def counts(pred,truth):
    tp=len(pred&truth)
    return dict(tp=tp,fp=len(pred)-tp,fn=len(truth)-tp,precision=tp/len(pred) if pred else 0.,
                recall=tp/len(truth),f1=2*tp/(len(pred)+len(truth)))


def verify_case(folder,row,record,prior):
    truth=read(row["truth"])
    if digest(row["truth"])!=row["truth_sha256"] or digest(folder/"projection.npz")!=record["projection"]:
        raise ValueError("Result or reference changed")
    checkpoint=folder/"out"/WORKING/"high_sensitivity_checkpoint"
    ids={g:i for i,g in enumerate((checkpoint/"gene_names.txt").read_text().splitlines())}
    sp=np.load(checkpoint/"gene_to_species.npy")
    target={tuple(sorted((ids[a],ids[b]))) for a,b in truth["ortholog_pairs"]}
    family={ids[g]:k for k,genes in truth["families"].items() for g in genes}
    if len(family)!=len(sp) or len(target)!=truth["ortholog_pair_count"]:
        raise ValueError("Incomplete truth")
    raw=labels(read_groups(folder/"out"/"orthohmm_orthogroups.txt",ids,named=True),len(ids))
    out=np.load(folder/"projection.npz")
    if not equivalent(raw,out["replayed"]):
        raise ValueError("Reconstructed control error")
    before=partition(raw,sp)
    after=partition(out["trial"],sp)
    if not before<=after:
        raise ValueError("Introduced deletion")
    for r,arm in ((prior,before),(record,after)):
        if any(abs(float(r[k])-v)>1e-14 for k,v in counts(arm,target).items()):
            raise ValueError("Count disagreement")
    for k in ("precision","recall","f1","tp","fp","fn"):
        if abs(float(record["d_"+k])-(float(record[k])-float(prior[k])))>1e-14:
            raise ValueError("Wrong contrast")
    new=after-before
    errors=new-target
    within=sum(family[i]==family[j] for i,j in errors)
    if len(new)!=int(record["added"]) or len(errors)!=int(record["d_fp"]):
        raise ValueError("Failure accounting")
    return dict(control_fn=len(target-before),novel_tp=len(new&target),novel_fp=len(errors),
        within_family_fp=within,between_family_fp=len(errors)-within,changed=len(new)>0,
        lower_p=float(record["d_precision"])<0)


def review(data):
    expected={(str(s),k) for s in SEEDS for k in CONDITIONS}
    if {(str(r["seed"]),r["condition"]) for r in data}!=expected or len(data)!=len(expected):
        raise ValueError("Missing or repeated simulation")
    results=[]
    for condition in (*CONDITIONS,"both"):
        subset=[r for r in data if condition=="both" or r["condition"]==condition]
        summary=paired(CHOICE,condition,subset)
        d={r["metric"]:r["delta"] for r in summary}
        worst=min(float(row["d_f1"]) for row in subset)
        advance=d["f1"]>0 and d["recall"]>0 and d["precision"]>=0 and worst>=-.005
        for row in summary:
            results.append(dict(**row,control_fn=sum(int(v["control_fn"]) for v in subset),
                at_recall_ceiling=sum(int(v["control_fn"])==0 for v in subset),
                min_seed_df=worst,point_gate=advance))
    return results


def run(label):
    binding=read(ROOT/"binding.json")
    if binding["verified"]!=digest(ROOT/"verified.json") or binding["choice"]!=CHOICE:
        raise ValueError("Changed challenge")
    data=read(ROOT/"verified.json")
    generation=cost(ROOT/"verified.json")
    table(HERE/"R196b_jobs.tsv",[generation])
    cases={(str(r["seed"]),r["condition"]):r for r in data["datasets"]}
    controls=[]
    trials=[]
    jobs=[]
    for i in range(4):
        directory=REC/f"results/{label}p{i}-{ROOT.name}"
        receipt=directory/"verified.json"
        meta=read(receipt)
        for k in ("inputs.json","attempts.tsv","scores.tsv"):
            if meta["files"][k]!=digest(directory/k):
                raise ValueError("Changed batch")
        inputs=read(directory/"inputs.json")
        if (inputs["index"]!=i or inputs["choice"]!=CHOICE or inputs["source"]!=digest(HERE/"spaced_challenge.py")
                or inputs["binding"]!=digest(ROOT/"binding.json")):
            raise ValueError("Incorrect batch")
        jobs.append(dict(batch=i,**cost(receipt)))
        for r,c in zip(rows(directory/"scores.tsv"),rows(directory/"attempts.tsv"),strict=True):
            key=r["seed"],r["condition"]
            if (key!=(c["seed"],c["condition"]) or r["experiment"]!=CHOICE or c["status"]!="complete"
                   or c["case"]!=f"{r['condition']}_{r['seed']}"):
                raise ValueError("Mispaired result")
            folder=directory/c["case"]
            detail=verify_case(folder,cases.pop(key),r,c)
            trials.append(dict(**r,**detail))
            controls.append(dict(**c,audit=digest(folder/"audit.json")))
    if cases:
        raise ValueError("Missing results")
    report=review(trials)
    for stem,values in (("R197_jobs",jobs),("R197_attempts",controls),("R197_scores",trials),
                        ("R198_clusters",report)):
        table(HERE/(stem+".tsv"),values)
    for r in report:
        print(r["condition"],r["metric"],r["delta"],r["low"],r["high"],r["point_gate"])


if __name__=="__main__":
    run(sys.argv[1] if len(sys.argv)>1 else "R197")
