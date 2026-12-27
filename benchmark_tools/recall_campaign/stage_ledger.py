"""R649: one auditable chain, with search evidence distinct from predictions."""
from collections import defaultdict

from common import HERE, digest
from endpoint_tables import keyed, values
from final_scores import check
from panel import ENDPOINTS, rows
from report import table

SCOPES = {
    "search": ("present","eligible","shared","four","usable","shortlist","selected",
               "positive_score","significant"),
    "edge": ("significant","edge","connected"),
    "best": ("significant","top","reciprocal"),
    "other": ("bidirectional","would_pass","first_singletons","profile_hit","profile_floor",
              "expansion","last_singletons"),
}
STAGES = ("initial","multipass","profile","pre_refine","seq","candidate","events","root","final")
INPUTS = ("TRACE_coverage","TRACE_evidence","TRACE_flow","TRACE_lost","R135_remaining",
          "R164_channels","R492_audit","R644c_origins","R644c_traits")


def balance(total,before,after,lost,gained):
    common = before-lost
    if (common<0 or min(lost,gained)<0 or common+gained!=after
            or total is not None and before+gained>total):
        raise ValueError(("Unbalanced transition",total,before,after,lost,gained))
    return common


def evidence(sheet,n):
    for block,stages in SCOPES.items():
        previous = "all positives"
        before = n
        for name in stages:
            v = sheet[block,name]
            if block=="other":
                previous,before = "all positives",n
            after,lost,gain = (int(v[k]) for k in ("available","lost","gained"))
            keep = balance(n,before,after,lost,gain)
            check(v["before"],before)
            check(v["raw_fraction"],after/n)
            yield dict(block=block,previous=previous,stage=name,product="evidence",references=n,
                 before=before,retained=keep,lost=lost,gained=gain,supported=after,missing=n-after,
                 raw_fraction=after/n,negative_support=v["negative_support"])
            previous,before = name,after
    for block in ("best","edge"):
        if sheet[block,"significant"]["available"]!=sheet["search","significant"]["available"]:
            raise ValueError("Significance denominator changed")


def product(e,stage):
    if e in ("OrthoBench","Three Kingdoms"):
        return "candidate repeated" if stage=="events" else "membership"
    return "native" if stage in ("events","root","final","phy_recovery") else "membership"


def prediction(e,previous,stage,n,before,prior_fp,row):
    tp,fp,fn = map(int,(row["tp"],row["fp"],row["fn"]))
    check(n,tp+fn)
    first = stage=="initial"
    gain = int(row["outside_rbnh_component" if first else "added_tp"])
    lost = before-(tp-gain) if first else int(row["lost_tp"])
    keep = balance(n,before,tp,lost,gain)
    if not first:
        check(row["retained_tp"],keep)
        check(row["retained_fp"],balance(None,prior_fp,fp,int(row["removed_fp"]),int(row["added_fp"])))
    p,r,f = values(row)
    return dict(block="recovery" if stage.endswith("_recovery") else "control",previous=previous,
        stage=stage,product=product(e,stage),references=n,before=before,retained=keep,lost=lost,
        gained=gain,supported=tp,missing=fn,raw_fraction=tp/n,fp=fp,retained_fp=row["retained_fp"],
        removed_fp=row["removed_fp"],added_fp=row["added_fp"],marginal_precision=row["marginal_precision"],
        precision=p,recall=r,f1=f)


def changed(mode,channels,traits,after):
    for key,channel in (("lost_tp","removed_tp"),("added_tp","added_tp"),
                        ("removed_fp","removed_fp"),("added_fp","added_fp")):
        check(traits[key],after[key])
        check(after[key],sum(int(r[channel]) for r in channels if r["mode"]==mode and r["subset"]=="full"))
    check(traits["fn"],int(after["fn"]))


def reconcile(origins,remaining,causes,before,after):
    by = {v["reason"]:int(v["count"]) for v in causes}
    if (len(by)!=11 or len(origins)!=11 or by!=
            {v["reason"]:int(v["misses"]) for v in origins}):
        raise ValueError("Original loss partition changed")
    for r in origins:
        check(r["misses"],int(r["recovered"])+int(r["still_missing"]))
    check(before["fn"],sum(by.values()))
    counts = {k:sum(int(v[k]) for v in origins) for k in ("recovered","still_missing")}
    check(after["added_tp"],counts["recovered"])
    check(after["fn"],counts["still_missing"]+int(after["lost_tp"]))
    if len(remaining)!=9:
        raise ValueError("Incomplete residual classification")
    check(after["fn"],sum(int(v["n"]) for v in remaining))
    check(after["lost_tp"],sum(int(v["new_error"]) for v in remaining))
    check(counts["still_missing"],sum(int(v["retained_error"]) for v in remaining))
    return dict(original_misses=before["fn"],recovered=counts["recovered"],
                persistent=counts["still_missing"],new_misses=after["lost_tp"],final_misses=after["fn"])


def group():
    out = defaultdict(lambda:defaultdict(list))
    for name in INPUTS:
        for r in rows(HERE/f"{name}.tsv"):
            out[r["endpoint"]][name].append(r)
    if set(out)!=set(ENDPOINTS):
        raise ValueError("Wrong endpoint roster")
    return out


def endpoint(e,data):
    cov, = data["TRACE_coverage"]
    ds,n = cov["dataset"],int(cov["references"])
    check(cov["total"],cov["present"])
    steps = list(evidence(keyed(data["TRACE_evidence"],"block","stage"),n))
    graph, = [r for r in steps if r["stage"]=="connected"]
    flow = {r["stage"]:r for r in data["TRACE_flow"]}
    if tuple(flow)!=STAGES or len(data["TRACE_flow"])!=len(STAGES):
        raise ValueError("Out of order")
    prev,before,fps = "connected",graph["supported"],None
    for stage,v in flow.items():
        steps.append(prediction(e,prev,stage,n,before,fps,v))
        prev,before,fps = stage,int(v["tp"]),int(v["fp"])
    audit = keyed(data["R492_audit"],"arm","mode")
    traits = keyed(data["R644c_traits"],"mode","stratum")
    for mode,parent in (("seq","seq"),("phy","final")):
        a,b = audit["control",mode],audit["recovery",mode]
        for k in ("tp","fp","fn","precision","recall","f1"):
            check(a[k],flow[parent][k])
        changed(mode,data["R164_channels"],traits[mode,"all"],b)
        rec = prediction(e,parent,mode+"_recovery",n,int(a["tp"]),int(a["fp"]),b)
        check(b["unit"],rec["product"])
        steps.append(rec)
    counts = reconcile(data["R644c_origins"],data["R135_remaining"],data["TRACE_lost"],
                       flow["final"],audit["recovery","phy"])
    return [dict(dataset=ds,endpoint=e,**s) for s in steps],dict(dataset=ds,endpoint=e,**counts)


def run():
    by = group()
    stages,misses = [],[]
    for e in ENDPOINTS:
        parts,omissions = endpoint(e,by[e])
        stages.extend(parts)
        misses.append(omissions)
    table(HERE/"R649_stages.tsv",stages)
    table(HERE/"R649_misses.tsv",misses)
    table(HERE/"R649_sources.tsv",[dict(asset=k+".tsv",sha256=digest(HERE/(k+".tsv"))) for k in INPUTS])


if __name__=="__main__":
    run()
