"""R613. Diagnose every paired cost contrast; never adjust elapsed time for host load."""
from collections import defaultdict
from math import isclose

from common import HERE
from panel import rows
from report import table
import timing_statistics as ts

METRICS = ts.MEASURES[:5]
PHASES = ("search","profile_expansion","clustering","phylogeny","missing_taxon_search","family_recovery")


def split(total,parts):
    phased = {name:parts.get(name,0.) for name in PHASES}
    remaining = total-sum(phased.values())
    if min(phased.values())<0 or remaining < -.001:
        raise ValueError("Invalid phase totals")
    return dict(**phased,other=remaining)


def paired(records,stages):
    groups,clocks = defaultdict(dict),defaultdict(dict)
    for stage in stages:
        item = clocks[stage["run"]]
        if stage["stage"] in item:
            raise ValueError("Duplicate phase")
        item[stage["stage"]] = stage
    for r in records:
        tag = r["block"],*ts.cell(r)
        p = groups[tag]
        if r["arm"] in p or r["run"] not in clocks:
            raise ValueError("Missing phase data or duplicate job")
        p[r["arm"]] = r
    for (block,size,mode),arms in sorted(groups.items()):
        old,new = arms["control"],arms["candidate"]
        if any(old[k]!=new[k] for k in ("genes","edges","candidates","gene_trees","alignments","search_data","tree")):
            raise ValueError("Different upstream result")
        header = dict(block=block,size=size,mode=mode,base=old["job"],candidate=new["job"],
                      control_first=int(old["position"])<int(new["position"]))
        for metric in METRICS[:2]:
            unit = "seconds" if metric=="wall_s" else "cpu_s"
            times = []
            for r in (old,new):
                source = clocks[r["run"]]
                if ("search" not in source or ("phylogeny" in source)!=(mode=="phy")
                      or any((q in source)!=(r is new) for q in PHASES[-2:])):
                    raise ValueError("Unexpected stages")
                times.append(split(float(r[metric]),{k:float(v[unit]) for k,v in source.items()}))
            a,b = times
            change = {k:b[k]-v for k,v in a.items()}
            base,candidate = float(old[metric]),float(new[metric])
            added = change["family_recovery"]+change["missing_taxon_search"]
            if (not isclose(sum(change.values()),candidate-base,abs_tol=1e-8)
                 or not isclose(added,float(new["added_stage_"+metric]),abs_tol=1e-5)):
                raise ValueError("Attribution failed")
            yield dict(**header,metric=metric,control_s=base,recovery_s=candidate,
                       ratio=candidate/base,over_10pct=candidate>1.1*base,
                       control_other=float(old["other_busy_cores"]),recovery_other=float(new["other_busy_cores"]),
                       added_stages_to_control=added/base,added_stages_to_total=added/candidate,
                       delta_s=candidate-base,other_stage_delta_s=candidate-base-added,
                       **{"delta_"+k+"_s":v for k,v in change.items()})


def archived(controls):
    index = {(r["block"],int(r["size"]),r["method"]):r for r in controls}
    if len(index)!=36 or len(controls)!=36:
        raise ValueError("Need the 36 previous observations")
    for size in (4,8,12):
        for mode in ("seq","phy"):
            for comparison in ("seq","phy"):
                for block in ("1","2","3"):
                    a = index[block,size,"new-"+mode]
                    b = index[block,size,"of-"+comparison]
                    if int(a["genes"])!=int(b["genes"]):
                        raise ValueError("Different gene inventory")
                    for name in METRICS:
                        yield dict(size=size,mode=mode,comparator_mode=comparison,metric=name,
                             block=block,e5c_job=a["job"],of_job=b["job"],e5c=float(a[name]),of=float(b[name]),
                             of_over_e5c=float(b[name])/float(a[name]),
                             e5c_other_cores=float(a["other_busy_cores"]),of_other_cores=float(b["other_busy_cores"]))


def summary(records):
    groups = defaultdict(list)
    for r in records:
        key = r["size"],r["mode"],r["comparator_mode"],r["metric"]
        groups[key].append(r["of_over_e5c"])
    for (size,mode,comp,metric),ratios in groups.items():
        if len(ratios)!=3:
            raise ValueError("Incomplete controls")
        yield dict(size=size,mode=mode,comparator_mode=comp,metric=metric,**ts.spread(ratios))


def run():
    fresh,stages,_ = ts.audited_blocks("ABC")
    ts.consistency(fresh)
    if len(fresh)!=36 or len(ts.crosscheck(fresh))!=6:
        raise ValueError("Incomplete checks")
    cost = list(paired(fresh,stages))
    controls = list(archived(list(rows(HERE/"R178b_controls.tsv"))))
    checked = {(r["control"],r["recovery"],r["metric"]):float(r["recovery_over_control"])
               for r in rows(HERE/"R179_paired.tsv") if r["metric"] in METRICS[:2]}
    for r in cost:
        if r["ratio"]!=checked.pop((r["base"],r["candidate"],r["metric"])):
            raise ValueError("Different R179 contrast")
    if checked or len(cost)!=36:
        raise ValueError("Incomplete R179 costs")
    table(HERE/"R613_attribution.tsv",cost)
    table(HERE/"R613_archived.tsv",controls)
    table(HERE/"R613_archive_summary.tsv",list(summary(controls)))


if __name__=="__main__":
    run()
