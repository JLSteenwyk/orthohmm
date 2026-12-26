"""Contrast copy guards on the exposed development and validation panels."""
from collections import defaultdict
from statistics import mean
from common import HERE,REC,digest,read
from panel import rows
from report import table
from screen_report import cost


def aggregate(label):
    base=REC/f"results/{label}-dev"
    path=base/"verified.json"
    meta=read(path)
    if meta["dataset"]!="dev" or meta["files"]["scores.tsv"]!=digest(base/"scores.tsv"):
        raise ValueError("Changed panel")
    groups=defaultdict(list)
    seen=set()
    for row in rows(base/"scores.tsv"):
        key=tuple(row[k] for k in ("stage","experiment","mode","condition","seed"))
        if key in seen:
            raise ValueError("Repeated seed")
        seen.add(key)
        groups[key[:4]].append(row)
    records=[]
    for (stage,method,mode,condition),panel in sorted(groups.items()):
        names=["tp","fp","fn","precision","recall","f1","d_tp","d_fp","d_precision","d_recall","d_f1"]
        values={k:mean(float(r[k]) for r in panel) for k in names}
        records.append(dict(stage=stage,experiment=method,mode=mode,condition=condition,
                   replicates=len(panel),lower_precision=sum(float(r["d_precision"])<0 for r in panel),
                   lowest_dp=min(float(r["d_precision"]) for r in panel),**values))
    table(HERE/f"{label}_jobs.tsv",[dict(run=label,**cost(path))])
    table(HERE/f"{label}_scores.tsv",records)


if __name__=="__main__":
    import sys
    aggregate(sys.argv[1])
