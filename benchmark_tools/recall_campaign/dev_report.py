"""Matched small-case summaries with explicit denominators; development only."""
from collections import defaultdict
from statistics import mean
from common import REC,HERE,digest,read
from panel import rows
from report import table
from screen_report import cost


def gather(run,parts,complete=True):
    data=[]
    jobs=[]
    seen=set()
    for label in parts:
        root=REC/f"results/{label}-dev"
        evidence=root/"verified.json"
        meta=read(evidence)
        if meta["stage"]!="dev" or digest(root/"scores.tsv")!=meta["files"]["scores.tsv"]:
            raise ValueError("Incorrect development scores")
        jobs.append(dict(run=label,**cost(evidence)))
        for r in rows(root/"scores.tsv"):
            key=(r["condition"],r["seed"],r["mode"],r.get("experiment","original"))
            if key in seen:
                raise ValueError(key)
            seen.add(key)
            data.append(r)
    if complete and len({(c,k) for c,k,m,e in seen})!=70:
        raise ValueError("Incomplete development panel")
    table(HERE/f"{run}_jobs.tsv",jobs)
    if run=="R034":
        table(HERE/f"{run}_scores.tsv",data)
        return
    keep=defaultdict(list)
    # Only report main mechanisms and uncombined policies for compactness.
    for r in data:
        a,s,t=r["experiment"].split(":")
        if t=="original" or s=="none":
            keep[r["mode"],r["experiment"],r["condition"]].append(r)
    def collate(items):
        summary={}
        for metric in ("tp","fp","fn","precision","recall","f1","d_tp","d_fp","d_precision","d_recall","d_f1"):
            summary[metric]=mean(float(r[metric]) for r in items)
        return summary
    result=[]
    for (mode,e,cond),items in sorted(keep.items()):
        result.append(dict(mode=mode,experiment=e,condition=cond,replicates=len(items),
                           **collate(items)))
    table(HERE/f"{run}_scores.tsv",result)


if __name__=="__main__":
    gather("R034",("R034b","R034c"))
    gather("R049",("R049","R049c"))
