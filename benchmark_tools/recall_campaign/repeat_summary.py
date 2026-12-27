"""R947. Verify scores and contrast ranking times, not whole workflows."""
from math import isfinite
from statistics import median

from common import HERE
from endpoint_tables import keyed
from report import table
from validation_register import records


LEVELS = ("winner","tied","runner_up","lower","novel")
EXAMPLES = ((1.,1.),(1.,1.125),(1.,2.),(1.,3.),(2.,1.),(3.,1.),(3.,2.))


def review_census(tag):
    ref, = records("R771_ranking")
    counts, = records("R769b_joins")
    failed, = records("R889b_counts")
    entries = keyed(records(tag+"_census"), "position")
    if set(entries)!={(k,) for k in LEVELS}:
        raise ValueError("Census classes")
    number = [int(entries[k,]["accepted"]) for k in LEVELS]
    changed = [int(entries[k,]["changed_in_failed_replay"]) for k in LEVELS]
    if not (all(0<=y<=x for x,y in zip(number,changed)) and
            sum(number[:-1])==int(ref["duplicates"])==int(counts["same"]) and
            sum(number)==int(counts["second"])==int(failed["accepted"]) and
            sum(changed)==int(failed["significant"]) and
            sum(changed[:-1])==int(failed["duplicate_conflict"])):
        raise ValueError("Census imbalance")
    return ref,counts


def examples(rows):
    cells = {}
    for row in rows:
        before,after = (float(row[k]) for k in ("before","after"))
        width,new = int(row["genes"]),row["implementation"]=="new"
        # Primary target 1 always has score 2 and appears before target 2.
        # In the compact method a later larger duplicate can become the
        # final best, but the sparse method checked the winner on arrival.
        caught = before>2 or (width==3 and after>2)
        stopped = before!=after and (new or caught)
        key = width,row["implementation"],before,after
        if key in cells or row["outcome"]!=("stopped" if stopped else "ranked"):
            raise ValueError(("Wrong score check",row))
        cells[key] = stopped
    wanted = {(n,method,x,y) for n in (3,130) for method in ("old","new") for x,y in EXAMPLES}
    if wanted!=set(cells):
        raise ValueError("Incomplete challenge")
    return cells


def pairs(raw):
    at = {}
    before = None
    high = 0
    for row in raw:
        k = int(row["block"])
        arm = row["implementation"]
        values = tuple(row[f] for f in ("genes","primary","secondary","ranked","inputs","ranks"))
        if before is not None and before!=values:
            raise ValueError("Different evidence")
        before = values
        peak = int(row["cumulative_process_kib"])
        if (peak<high or not peak or (arm,k) in at or int(row["position"])!=(
                1 if arm==("old" if k in (0,1,3) else "new") else 2)):
            raise ValueError("Duplicate block, order or peak")
        high = peak
        if any(not isfinite(float(row[t])) or float(row[t])<=0 for t in ("cpu_s","wall_s")):
            raise ValueError("Missing timing")
        at[arm,k] = row
    if set(at)!={(a,i) for a in ("old","new") for i in range(5)}:
        raise ValueError("Missing block")
    return at


def measurements(rows,sample):
    at = pairs(rows)
    ref, = (records("R711_cli",source="R144") if sample=="qfo"
            else records("R179_records",run="R179A02-ob4-seq"))
    if ref["genes"]!=at["old",0]["genes"]:
        raise ValueError("Different input size")
    for metric in ("wall_s","cpu_s"):
        a,b = ([float(at[arm,i][metric]) for i in range(1,5)] for arm in ("old","new"))
        delta = [y-x for x,y in zip(a,b)]
        ratio = [y/x for x,y in zip(a,b)]
        yield dict(sample=sample,metric=metric,blocks=len(delta),
                   old=median(a),new=median(b),paired_change=median(delta),
                   low_change=min(delta),high_change=max(delta),ratio=median(ratio),
                   min_ratio=min(ratio),max_ratio=max(ratio),archived_total=float(ref[metric]),
                   investigate=int(sample=="qfo" and metric=="cpu_s" and
                       (median(delta)>.01*float(ref[metric]) or median(ratio)>1.1)))


def result(tag,scope="R945"):
    ref,counts = review_census(scope)
    examples(records(tag+"_challenge"))
    all_rows = records(tag+"_runs")
    if len(all_rows)!=20:
        raise ValueError("Unknown comparison sizes")
    for sample in ("ob4","qfo"):
        rows = [r for r in all_rows if r["sample"]==sample]
        if sample=="qfo" and any(r["ranks"]!=ref["digests"] or r["ranked"]!=ref["ranked"]
                or r["primary"]!=counts["first"] or r["secondary"]!=counts["second"]
                or not r["inputs"].endswith(":"+counts["primary"]+":"+counts["supplement"]) for r in rows):
            raise ValueError("Different QfO reference")
        yield from measurements(rows,sample)


def run():
    table(HERE/"R947_effects.tsv",list(result("R946")))


if __name__=="__main__":
    run()
