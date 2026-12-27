"""R643: paired robustness effects, not another method selection step."""
from collections import defaultdict
from statistics import mean, median

from common import HERE, digest
from panel import ENDPOINTS, rows
from report import table

GUARDS = ("open","roots","disjoint","covered","all")
BASE = "vs_selected_"


def index(run):
    records = defaultdict(dict)
    registry = list(rows(HERE/f"{run}_screen.tsv"))
    metrics = {r["experiment"]:r for r in registry}
    for row in rows(HERE/f"{run}_scores.tsv"):
        key = row["experiment"]
        arm = records[key]
        ep = row["endpoint"]
        if ep in arm or row["mode"]!="phy":
            raise ValueError("Incorrect endpoint")
        if int(row[BASE+"lost_tp"]) or int(row[BASE+"removed_fp"]):
            raise ValueError("Not additive")
        for metric,added in (("tp","added_tp"),("fp","added_fp")):
            if int(row[metric])!=int(row[BASE+"retained_"+metric])+int(row[BASE+added]):
                raise ValueError("Incorrect event totals")
        arm[ep] = row
    if set(records)!=set(metrics) or len(metrics)!=len(registry):
        raise ValueError("Unpaired screen")
    for key,arm in records.items():
        r = metrics[key]
        if set(arm)!=set(ENDPOINTS):
            raise ValueError("Missing endpoint")
        delta = mean(float(x[BASE+"delta_f1"]) for x in arm.values())
        if abs(float(r["d_mean"])-delta)>1e-14:
            raise ValueError("Reported effect differs from endpoints")
        if (r["advance"]=="True")!=((r["point_gate"]=="True") and float(r["d_mean"])>=.002):
            raise ValueError("Gate changed")
    return records,metrics


def paired(before,after):
    # Differences of counts are not individual transitions: policies
    # with different components and guards are not necessarily nested.
    for name in ("retained_tp","retained_fp"):
        if before[BASE+name]!=after[BASE+name]:
            raise ValueError("Unmatched control")
    delta = {}
    for metric in ("added_tp","added_fp"):
        delta[metric+"_a"] = int(before[BASE+metric])
        delta[metric+"_b"] = int(after[BASE+metric])
        delta["change_"+metric] = delta[metric+"_b"]-delta[metric+"_a"]
    for metric in ("precision","recall","f1"):
        delta["change_"+metric] = float(after[metric])-float(before[metric])
        if abs(delta["change_"+metric]-float(after[BASE+"delta_"+metric])+
                float(before[BASE+"delta_"+metric]))>1e-14:
            raise ValueError("Unmatched score")
    return delta


def run(dest="R643"):
    original,m0 = index("R637")
    robust,m1 = index("R642")
    summary,detail = [],[]
    groups = defaultdict(list)
    for key,result in robust.items():
        source,method,scope,guard = key.split(".")
        if guard not in GUARDS or method not in {"gene","edge"} or scope not in {"all","limited"}:
            raise ValueError("Unknown check")
        targets = []
        if scope=="limited":
            targets.append(("plain",source+"-"+guard,original,m0))
        other = f"{source}.edge.{scope}.{guard}"
        if method=="gene" and other in robust:
            targets.append(("edge",other,robust,m1))
        for label,ref,arms,registry in targets:
            groups[label,method,scope].append((ref,key,registry[ref],m1[key]))
            for ep in ENDPOINTS:
                detail.append(dict(control=ref,treatment=key,endpoint=ep,scope=scope,
                                   **paired(arms[ref][ep],result[ep])))
    for (control,treatment,scope),items in sorted(groups.items()):
        if not items or len(items)%len(GUARDS):
            raise ValueError("Incomplete set of guards")
        for a,b,_,_ in items:
            if any(b.rsplit(".",1)[0]+"."+g not in robust for g in GUARDS):
                raise ValueError("Unmatched guards")
        scores = [float(b["d_mean"])-float(a["d_mean"]) for _,_,a,b in items]
        summary.append(dict(control=control,treatment=treatment,scope=scope,n=len(items),
                  pass_a=sum(a["point_gate"]=="True" for _,_,a,_ in items),
                  pass_b=sum(b["point_gate"]=="True" for _,_,_,b in items),
                  improved=sum(x>0 for x in scores),equal=sum(x==0 for x in scores),
                  diff_mean_F1_median=median(scores),diff_mean_F1_min=min(scores),
                  diff_mean_F1_max=max(scores)))
    table(HERE/f"{dest}_effects.tsv",detail)
    table(HERE/f"{dest}_paired.tsv",summary)
    table(HERE/f"{dest}_sources.tsv",[dict(name=f,sha256=digest(HERE/f))
          for run in ("R637","R640","R641","R642") for f in
          [p.name for p in sorted(HERE.glob(f"{run}_*.tsv"))]])


if __name__=="__main__":
    run()
