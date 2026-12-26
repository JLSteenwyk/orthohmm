"""R490b. Disallow retesting a rejected parent disguised as an inert veto."""
from collections import defaultdict
from statistics import mean

from common import HERE,REC
from other_reports import collect
from panel import rows
from partial_review import source
from report import table
from widen_report import gates


def decision(row,items):
    counts=gates(items)
    changes={stage+"_edits":sum(int(z["parent_edits"]) for z in items if z["stage"]==stage)
             for stage in ("dev","validation")}
    distinct=min(changes.values())>0
    return dict(experiment=row["experiment"],point=row["point_gate"],d_mean=row["d_mean"],**counts,
                **changes,distinct=distinct,**summary(items),
                advance=row["advance"]=="True" and distinct and counts["transfer"],selected=False)


def summary(part):
    sums={k:sum(int(r[k]) for r in part) for k in
          ("additions","withdrawals","added_tp","lost_tp","d_tp","d_fp","cross_roots")}
    if (sums["d_tp"]!=sums["added_tp"]-sums["lost_tp"]
        or sums["d_tp"]+sums["d_fp"]!=sums["additions"]-sums["withdrawals"]):
        raise ValueError("Masked churn")
    averages={"d_"+k:mean(float(r["d_"+k]) for r in part) for k in ("precision","recall","f1")}
    return dict(n=len(part),**sums,**averages,precision_losses=sum(float(r["d_precision"])<0 for r in part))


def run():
    collect("R490b",["dev"],["attempts"])
    job,=rows(HERE/"R490b_jobs.tsv")
    root=REC/"results/R490b-dev"
    receipt=source(root,job["sha256"])
    for code,key in (("R488","method"),("R489","screen")):
        for item in rows(HERE/(code+"_jobs.tsv")):
            proof=source(REC/f"results/{code}-{item['dataset']}",item["sha256"])
            if proof["code"]!=receipt[key] or (code=="R488" and proof["kernel"]!=receipt["kernel"]):
                raise ValueError("Different method")
    attempts=list(rows(root/"attempts.tsv"))
    key=lambda r:(r["stage"],r["condition"],r["seed"])
    eligible={key(r) for r in attempts if r["status"]=="complete"}
    if len(attempts)!=105 or len(eligible)!=98 or len(set(map(key,attempts)))!=105:
        raise ValueError("Roster mismatch")
    blocks,panels=defaultdict(list),defaultdict(list)
    for r in rows(root/"cases.tsv"):
        blocks[r["experiment"]].append(r)
    for r in rows(root/"support.tsv"):
        panels[r["stage"],r["condition"],r["panel"]].append(r)
    signals,decisions,details=[],[],[]
    for (s,c,p),part in sorted(panels.items()):
        metrics={k:sum(int(v[k]) for v in part) for k in part[0] if k not in ("stage","condition","seed","panel")}
        signals.append(dict(stage=s,condition=c,panel=p,n=len(part),**metrics))
    for v in rows(HERE/"R489_screen.tsv"):
        k=v["experiment"]
        items=blocks.pop(k)
        if len(items)!=98 or set(map(key,items))!=eligible:
            raise ValueError("Missing simulations")
        by=defaultdict(list)
        for r in items:
            by[r["stage"],r["condition"]].append(r)
        for (s,c),part in sorted(by.items()):
            details.append(dict(experiment=k,stage=s,condition=c,**summary(part),
                                edits=sum(int(r["parent_edits"]) for r in part)))
        decisions.append(decision(v,items))
    if len(decisions)!=58 or blocks or len(signals)!=56:
        raise ValueError("Incomplete results")
    winners=[r for r in decisions if r["advance"]]
    if winners:
        choice=min(winners,key=lambda r:(-float(r["d_mean"]),-r["min_P"],r["experiment"]))
        choice["selected"]=True
        print(choice)
    table(HERE/"R490b_conditions.tsv",details)
    table(HERE/"R490b_decisions.tsv",decisions)
    table(HERE/"R490b_support.tsv",signals)
    print(len(winners),"advance")


if __name__=="__main__":
    run()
