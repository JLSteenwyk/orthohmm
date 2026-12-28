"""R978. Audit a separate three-version contrast on the four-input Seq workload."""
from statistics import median

from common import HERE
from endpoint_tables import keyed
from release_products import EXTRA, RESOURCES, assess, plan, same, schedule
from report import table
from validation_register import records


VERSIONS = ("original","frozen","release")
CONTRASTS = (("release","original"),("frozen","original"),("release","frozen"))
PRODUCTS = ("dataset","mode","size","block","arm","genes","groups","output",
            "scientific_files","partition","search_data","edges","recovery")


def components(planned,observed,stages,first):
    schedule(planned,observed,stages,first)
    refs = keyed(records("R179_records",size="4",mode="seq"),"block","arm")
    seen = keyed(stages,"run","stage")
    facts = []
    if len(observed)!=9 or len({r["samples_sha256"] for r in observed})!=9:
        raise ValueError("Missing runs or repeated measurements")
    for j,(p,r) in enumerate(zip(planned,observed,strict=True)):
        same(p,r,("block","position","arm","version","size"))
        block,position = divmod(j,3)
        if (r["version"]!=VERSIONS[(block+position)%3] or r["block"]!="ABC"[block]
                or int(r["position"])!=position+1):
            raise ValueError("Unbalanced order")
        ref = refs[r["block"],r["arm"]]
        same(r,ref,PRODUCTS)
        if (r["prior"]!=ref["receipt"] or r["job"]==ref["job"]
                or r["receipt"]==r["prior"] or r["samples_sha256"]==ref["samples_sha256"]):
            raise ValueError("Prior receipt or measurements reused")
        row = {k:r[k] for k in ("block","version","position","run","job","other_busy_cores","busy_siblings")}
        for metric in ("wall_s","cpu_s"):
            total = float(r[metric])
            added = sum(float(seen[r["run"],k][metric]) for k in sorted(EXTRA)
                        if r["arm"]=="candidate")
            if metric=="wall_s" and added>total:
                raise ValueError("Inconsistent elapsed time")
            row[metric] = total
            row["recovery_"+metric] = added
            row["remaining_"+metric] = total-added
        row["task_peak_bytes"] = int(r["task_memory_peak_bytes"])
        facts.append(row)
    return facts


def ratios(observed,pairs,summary):
    launches = keyed(observed,"block","version")
    readings = keyed(pairs,"block","version","reference","metric")
    aggregates = keyed(summary,"version","reference","metric")
    result = []
    for x,y in CONTRASTS:
        for k in RESOURCES+(tuple(s+"_s" for s in sorted(EXTRA)) if y=="frozen" else ()):
            ratios = []
            for block in "ABC":
                a,b = (launches[block,i] for i in (x,y))
                row = readings.pop((block,x,y,k))
                ratio = float(a[k])/float(b[k])
                values = dict(ratio=ratio,value=a[k],prior=b[k],
                              other_busy=a["other_busy_cores"],prior_busy=b["other_busy_cores"])
                if any(float(row[f])!=float(v) for f,v in values.items()):
                    raise ValueError(("Invalid within-block ratio",block,x,y,k))
                ratios.append(ratio)
            med = median(ratios)
            counts = dict(n=3,median=med,minimum=min(ratios),maximum=max(ratios),
                          mad=median(abs(z-med) for z in ratios))
            saved = aggregates.pop((x,y,k))
            if any(float(saved[f])!=v for f,v in counts.items()):
                raise ValueError(("Invalid ratio summary",x,y,k))
            result.append(dict(version=x,reference=y,metric=k,**dict(zip("ABC",ratios)),**counts))
    if readings or aggregates:
        raise ValueError("Unexpected contrast")
    return result


def run():
    full = records("R542_records")
    _,first = assess(plan("R540"),full,records("R542_stages"))
    trials = records("R615_records")
    if {r["job"] for r in full}&{r["job"] for r in trials}:
        raise ValueError("Cohorts shared a launch")
    blocks = components(plan("R614"),trials,records("R615_stages"),first)
    comparison = ratios(trials,records("R615_pairs"),records("R615_summary"))
    table(HERE/"R978_blocks.tsv",blocks)
    table(HERE/"R978_ratios.tsv",comparison)


if __name__=="__main__":
    run()
