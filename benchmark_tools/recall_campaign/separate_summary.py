"""R257. No pooling of conditions for precision/accuracy gates."""
from collections import defaultdict
from statistics import mean
from common import HERE,REC,digest,read
from other_reports import collect
from panel import rows
from report import table
from stress_report import paired


def combine(scores,screen):
    by = defaultdict(list)
    seen = set()
    for r in scores:
        label,stage,condition = (r[k] for k in ("experiment","stage","condition"))
        key = (label,stage,condition,r["seed"])
        if key in seen:
            raise ValueError("Duplicate seed or rule")
        seen.add(key)
        by[label,stage,condition].append(r)
    panel = {r["experiment"]:r for r in screen}
    exposure = {(s,c,k) for _,s,c,k in seen}
    if seen!={(a,s,c,k) for s,c,k in exposure for a in panel}:
        raise ValueError("Unequal inputs")
    intervals,keep = [],[]
    for label in sorted(panel):
        changes = []
        for (arm,stage,c),values in sorted(by.items()):
            if arm!=label:
                continue
            for row in paired(label,c,values):
                intervals.append(dict(stage=stage,**row))
                if row["metric"] in ("precision","f1"):
                    changes.append(row["delta"])
        if not changes:
            raise ValueError("No changes measured")
        data = [r for r in scores if r["experiment"]==label]
        strict = panel[label]["advance"]=="True" and min(changes)>=0
        keep.append(dict(experiment=label,min_d=min(changes),advance=strict,
                    inactive=sum(int(r["added"])==0 for r in data),cases=len(data),
                    decline_cases=sum(float(r["d_precision"])<0 for r in data),
                    mean_d_precision=mean(float(r["d_precision"]) for r in data),
                    mean_d_recall=mean(float(r["d_recall"]) for r in data),
                    added_tp=sum(int(r["d_tp"]) for r in data),added_fp=sum(int(r["d_fp"]) for r in data)))
    return intervals,keep


def report():
    collect("R257",["dev"],["scores"])
    base = REC/"results/R257-dev"
    meta = read(base/"verified.json")
    if (meta["parent"]!=digest(REC/"results/R250b-dev/scores.tsv") or
          meta["issue"]!=digest(HERE/"separate_calls.py") or meta["code"]!=digest(HERE/"separate_small.py")):
        raise ValueError("Wrong implementation")
    scores = list(rows(HERE/"R257_scores.tsv"))
    screen = list(rows(HERE/"R256_screen.tsv"))
    intervals,keep = combine(scores,screen)
    if len(keep)!=5 or len(intervals)!=210 or len(scores)!=490:
        raise ValueError("Missing data")
    table(HERE/"R257_intervals.tsv",intervals)
    table(HERE/"R257_gate.tsv",keep)


if __name__=="__main__":
    report()
