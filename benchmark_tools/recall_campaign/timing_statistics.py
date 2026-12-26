"""Descriptive R179 matched-resource contrasts, separate from the archival panel."""
import argparse
from collections import defaultdict
from math import isfinite
from statistics import median

from common import HERE,REC,digest,read
from panel import rows
from report import table
from screen_report import cost
import paired_timing
from paired_timing import consistency,plan


MEASURES=("wall_s","cpu_s","peak_anon_bytes","task_memory_peak_bytes","peak_rss_bytes",
          "utilization","other_busy_cores","busy_siblings")
EXTRA=("added_stage_wall_s","added_stage_cpu_s")


def spread(values):
    if not values or not all(isfinite(x) for x in values):
        raise ValueError("Need observed finite values")
    med=median(values)
    return dict(n=len(values),median=med,minimum=min(values),maximum=max(values),
                mad=median([abs(x-med) for x in values]) if len(values)>1 else None)


def cell(x):
    return (int(x["size"]),x["mode"])


def inventory(fresh,prior):
    arms={"candidate":"recovery","control":"contemporary_baseline"}
    for r in fresh:
        yield arms[r["arm"]],cell(r),r
    for r in prior:
        method,mode=r["method"].split("-")
        yield {"new":"archive_baseline","of":"archive_orthofinder"}[method],(int(r["size"]),mode),r


def summaries(fresh,prior):
    values=defaultdict(list)
    for source,(size,mode),r in inventory(fresh,prior):
        for metric in MEASURES+(EXTRA if source=="recovery" else ()):
            values[source,size,mode,metric].append(float(r[metric]))
    return [dict(source=source,size=size,mode=mode,metric=metric,**spread(nums))
            for (source,size,mode,metric),nums in sorted(values.items())]


def historical(stats):
    index={(r["source"],r["size"],r["mode"],r["metric"]):r for r in stats}
    result=[]
    for (arm,size,mode,metric),cand in sorted(index.items()):
        if arm!="recovery" or metric not in MEASURES[:5]:
            continue
        for source in ("archive_baseline","archive_orthofinder"):
            for ref_mode in (("seq","phy") if source=="archive_orthofinder" else (mode,)):
                base=index[source,size,ref_mode,metric]
                if base["n"]!=3:
                    raise ValueError("Expected three archived controls")
                result.append(dict(size=size,mode=mode,metric=metric,archive=source,
                       archived_mode=ref_mode,n_archive=base["n"],n_recovery=cand["n"],
                       archive_median=base["median"],recovery_median=cand["median"],
                       unpaired_recovery_over_archive=cand["median"]/base["median"],
                       unpaired_archive_over_recovery=base["median"]/cand["median"]))
    return result


def contrasts(fresh):
    key={(r["block"],*cell(r),r["arm"]):r for r in fresh}
    if len(key)!=len(fresh):
        raise ValueError("Duplicate arm")
    values=defaultdict(list)
    details=[]
    for (block,size,mode,arm),base in sorted(key.items()):
        if arm!="control":
            continue
        other=key[block,size,mode,"candidate"]
        if abs(int(base["position"])-int(other["position"]))!=1:
            raise ValueError("Not paired")
        for metric in MEASURES[:5]:
            a,b=float(base[metric]),float(other[metric])
            if min(a,b)<=0:
                raise ValueError("Nonpositive cost")
            values[size,mode,metric].append(b/a)
            details.append(dict(block=block,size=size,mode=mode,metric=metric,control=base["job"],
               recovery=other["job"],control_first=int(base["position"])<int(other["position"]),
               control_value=a,recovery_value=b,recovery_over_control=b/a,
               control_other_cores=base["other_busy_cores"],recovery_other_cores=other["other_busy_cores"]))
    ratios=[dict(size=size,mode=mode,metric=metric,**spread(items),
                 over_10pct=sum(x>1.10 for x in items),median_over_10pct=median(items)>1.10)
           for (size,mode,metric),items in sorted(values.items())]
    return details,ratios


def stages(records,times):
    lookup={r["run"]:r for r in records}
    if len(lookup)!=len(records):
        raise ValueError("Repeated timing folder")
    group=defaultdict(list)
    seen=set()
    for t in times:
        r=lookup[t["run"]]
        if r["job"]!=t["job"] or (t["run"],t["stage"]) in seen:
            raise ValueError("Duplicated or inconsistent stage")
        seen.add((t["run"],t["stage"]))
        for metric,number in (("wall_s",float(t["seconds"])),("cpu_s",float(t["cpu_s"])),
                       ("wall_share",float(t["seconds"])/float(r["wall_s"])),
                       ("cpu_share",float(t["cpu_s"])/float(r["cpu_s"]))):
            key=(r["arm"],*cell(r),t["stage"],metric)
            group[key].append(number)
    if any((name,"search") not in seen for name in lookup):
        raise ValueError("Missing stage")
    return [dict(arm=arm,size=size,mode=mode,stage=stage,metric=m,**spread(v))
            for (arm,size,mode,stage,m),v in sorted(group.items())]


def crosscheck(records):
    links=[]
    for mode,inference,scorer in (("seq","R145","R159"),("phy","R142","R160")):
        path=REC/"confirmation"/(inference+"-ob-"+mode)
        control=read(path/"validation.json")
        audit=REC/"results"/(scorer+"-ob")
        a=read(audit/"audit.json")
        check=read(path/"verified.json")
        if (a["receipt"]!=digest(path/"verified.json") or a["cpus"]!=8 or a["scope"]!="accuracy_only"
                or read(audit/"verified.json")["files"]["audit.json"]!=digest(audit/"audit.json")
                or check["files"]["validation.json"]!=digest(path/"validation.json")):
            raise ValueError("Accuracy-run control is not validated")
        for r in records:
            if (r["arm"],cell(r))!=("candidate",(12,mode)):
                continue
            for k in ("genes","groups","partition","output","scientific_files","pairs","tree","events","recovery_sha256"):
                key={"pairs":"native","recovery_sha256":"evidence"}.get(k,k)
                if str(control.get(k,"NA"))!=str(r[key]):
                    raise ValueError(f"{k} changed with CPU budget: {r['run']}")
            if r["search_data"]!=a["search"] or r["edges"]!=a["edges"]:
                raise ValueError("Upstream changed with CPU budget")
            links.append(dict(mode=mode,block=r["block"],accuracy_job=a["job"],timing_job=r["job"],
                 accuracy_receipt=a["receipt"],timing_receipt=r["receipt"],matched=True))
    return links


def audited_blocks(blocks):
    fresh,times,jobs=[],[],[]
    for block in blocks:
        root=REC/f"results/R179-{block}"
        receipt=root/"verified.json"
        proof=read(receipt)
        if (proof["dataset"]!=block or proof["source"]!=digest(paired_timing.__file__)
                or proof["plan"]!=paired_timing.PLAN):
            raise ValueError("Timing block has a different plan or auditor")
        for file in ("records.tsv","stages.tsv"):
            if digest(root/file)!=proof["files"][file]:
                raise ValueError("Timing block changed")
        data=list(rows(root/"records.tsv"))
        if not data or any(r["block"]!=block for r in data):
            raise ValueError("Mismatched block")
        fresh.extend(data)
        times.extend(dict(block=block,**r) for r in rows(root/"stages.tsv"))
        jobs.append(dict(run="R179",block=block,**cost(receipt)))
    return fresh,times,jobs


def compare(blocks):
    fresh,times,jobs=audited_blocks(blocks)
    prior=list(rows(HERE/"R178b_controls.tsv"))
    planned=[r for r in plan() if r["block"] in blocks]
    observed={r["run"] for r in fresh}
    if any(r["run"] not in observed and not r["optional_control"] for r in planned):
        raise ValueError("Missing required runs")
    if [r["run"] for r in fresh]!=[r["run"] for r in planned if r["run"] in observed]:
        raise ValueError("Order changed")
    consistency(fresh)
    links=crosscheck(fresh)
    if len(links)!=len(blocks)*2:
        raise ValueError("Missing accuracy controls")
    stats=summaries(fresh,prior)
    details,ratios=contrasts(fresh)
    for stem,out in (("jobs",jobs),("records",fresh),("stages",times),
                     ("across_cpus",links),("summary",stats),("paired",details),("ratios",ratios),
                     ("historical",historical(stats)),("breakdown",stages(fresh,times))):
        table(HERE/("R179_"+stem+".tsv"),out)
    print(len(fresh),"timed commands",len(links),"accuracy links",len(details)//5,"pairs")


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("blocks",choices=["A","AB","ABC"])
    compare(p.parse_args().blocks)
