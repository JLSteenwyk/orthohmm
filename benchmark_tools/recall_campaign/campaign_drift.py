"""R713: the identical baseline as a check on cross-campaign comparability.

No adjusted ratios. Each time window is a separate experiment. Compare
ranges, never align nominal block or repeat identifiers across windows.
"""
from collections import defaultdict
from itertools import product
from math import isfinite
from statistics import median

from common import HERE
from panel import rows
from report import table


STRATA = tuple(product(("4","8","12"),("seq","phy")))
ITEMS = ("wall_s","cpu_s","peak_anon_bytes","peak_rss_bytes","task_memory_peak_bytes",
         "utilization","other_busy_cores","busy_siblings")
CHECK = ("genes","groups","partition","output","scientific_files")
TREE = ("events","tree","pairs")


def verified(records,tag):
    result = defaultdict(list)
    for r in records:
        if tag=="archive":
            method,mode = r["method"].split("-")
            if method!="new":
                continue
        else:
            if r["arm"]!="control":
                continue
            mode = r["mode"]
            r = dict(r,pairs=r["native"])
        result[r["size"],mode].append(r)
    if set(result)!=set(STRATA) or any(len(group)!=3 for group in result.values()):
        raise ValueError("Missing baseline")
    selected = [r for group in result.values() for r in group]
    labels = set("123" if tag=="archive" else "ABC")
    if len({r["job"] for r in selected})!=18 or any(
            {r["block"] for r in g}!=labels for g in result.values()):
        raise ValueError("Repeated block")
    return result


def contrast(early,late):
    if (len(early)!=3 or len(late)!=3 or min(early+late)<0 or
            not all(map(isfinite,early+late)) or median(early)<=0):
        raise ValueError("Invalid measurements")
    a,b = median(early),median(late)
    return dict(earlier_min=min(early),earlier=a,earlier_max=max(early),
                later_min=min(late),later=b,later_max=max(late),change=b-a,
                later_over_earlier=b/a,separated=min(late)>max(early) or max(late)<min(early))


def collect(first,second,costs):
    old = verified(first,"archive")
    new = verified(second,"later")
    for size,mode in STRATA:
        a,b = old[size,mode],new[size,mode]
        for field in CHECK+(TREE if mode=="phy" else ()):
            values = {r[field] for r in a+b}
            if len(values)!=1 or values.intersection({"NA",""}):
                raise ValueError(("Changed baseline products",size,mode,field))
        if len({r["job"] for r in a+b})!=6:
            raise ValueError("Recycled trial")
        for metric in ITEMS:
            early,late = [[float(r[metric]) for r in group] for group in (a,b)]
            yield dict(size=size,mode=mode,quantity=metric,**contrast(early,late))
        stages = set(costs[a[0]["job"]])
        if not stages or any(set(costs[r["job"]])!=stages for r in a+b):
            raise ValueError("Unaudited stages")
        for name in sorted(stages):
            early,late = [[costs[r["job"]][name] for r in group] for group in (a,b)]
            yield dict(size=size,mode=mode,quantity=name+"_wall_s",**contrast(early,late))


def run():
    first = list(rows(HERE/"R178b_controls.tsv"))
    second = list(rows(HERE/"R179_records.tsv"))
    times = defaultdict(dict)
    for sheet in ("R178b_stages","R179_stages"):
        for r in rows(HERE/(sheet+".tsv")):
            job,key = r["job"],r["stage"]
            if r.get("definition","stages_wall_s")!="stages_wall_s":
                continue
            if key in times[job]:
                raise ValueError("Repeated stage")
            times[job][key] = float(r["seconds"])
    table(HERE/"R713_drift.tsv",list(collect(first,second,times)))


if __name__=="__main__":
    run()
