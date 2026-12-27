"""R766. Exact accounting of pair precision in the broad-panel follow-up.

This is an allocation of observed changes with a common denominator,
not the response to disabling an inference step.
"""
from itertools import product

import numpy as np

from broad_precision import capacity
from broad_report import SEEDS,SIZES,SCOPES,data,draws,describe
from dense_errors import index,CHANNELS,CATEGORIES
from common import HERE
from endpoint_tables import keyed
from report import table
from validation_register import records,check


FIELDS = ("added_tp",*CATEGORIES,"lost_tp","removed_fp")


def contributions(summary,changes,classified):
    t,f = summary["control_tp"],summary["control_fp"]
    u,v = summary["recovery_tp"],summary["recovery_fp"]
    denominator = (t+f)*(u+v)
    if (t+int(changes["added_tp"])-int(changes["lost_tp"])!=u or
            f+int(changes["added_fp"])-int(changes["removed_fp"])!=v or
            sum(r["tp"] for r in classified.values())!=int(changes["added_tp"]) or
            sum(r["fp"] for r in classified.values())!=int(changes["added_fp"]) or
            set(classified)!=set(CHANNELS)):
        raise ValueError("Not an exhaustive partition of additions")
    result = {}
    for source in CHANNELS:
        r = classified[source]
        if sum(r[key] for key in CATEGORIES)!=r["fp"]:
            raise ValueError("Unassigned errors")
        signed = {k:-t*r[k] for k in CATEGORIES}
        old = source=="same_source"
        signed.update(added_tp=r["tp"]*f,lost_tp=-f*int(changes["lost_tp"]) if old else 0,
                      removed_fp=t*int(changes["removed_fp"]) if old else 0)
        signed["net"] = sum(signed.values())
        result[source] = signed
    result["all"] = {k:sum(v[k] for v in result.values()) for k in (*FIELDS,"net")}
    if result["all"]["net"]!=u*f-v*t:
        raise ValueError("Incorrect signed change")
    check(result["all"]["net"]/denominator,summary["d_precision"],"identity")
    return {k:{m:x/denominator for m,x in totals.items()} for k,totals in result.items()}


def history(n,scope,seed,scores,expected,inventory,original):
    k = str(n),scope,str(seed)
    x,y = [scores[n,scope,"phy",arm,seed] for arm in ("control","recovery")]
    if x["status"]!="complete" or y["status"]!="complete" or x["positives"]!=y["positives"]:
        raise ValueError("Not a paired history")
    summary = capacity(*(int(r[field]) for r,field in
        ((x,"tp"),(x,"fp"),(x,"positives"),(y,"tp"),(y,"fp"))))
    if scope=="full":
        archived = original[str(n),str(seed)]
        for field,value in summary.items():
            if value is None or isinstance(value,bool):
                if archived[field]!=("NA" if value is None else str(value)):
                    raise ValueError("Changed boundary")
            else:
                check(archived[field],value,field)
    pair = expected[k]
    added = {c:inventory[k,c,"all"] for c in CHANNELS}
    allocation = contributions(summary,pair,added)
    excess = summary["remove_fp"]
    need = summary["remove_at_full_recall"]
    return dict(taxa=n,scope=scope,seed=seed,**summary,
                added_fp=pair["added_fp"],remove_share=(excess/int(pair["added_fp"]) if int(pair["added_fp"]) else None),
                min_share=(need/int(pair["added_fp"]) if int(pair["added_fp"]) else None),
                removes_exceed_additions=excess>int(pair["added_fp"])),allocation


def derive(scores,changes,origins,full):
    original = keyed((r for r in full if r["mode"]=="phy"),"taxa","seed")
    expected,inventory = index(origins,changes)
    w = draws()
    bounds,channels = [],[]
    for n,scope in product(SIZES,SCOPES):
        rows = []
        for seed in SEEDS:
            row,effects = history(n,scope,seed,scores,expected,inventory,original)
            bounds.append(row)
            rows.append(effects)
        for source,metric in product((*CHANNELS,"all"),(*FIELDS,"net")):
            values = np.array([r[source][metric] for r in rows])
            channels.append(dict(taxa=n,scope=scope,source=source,metric=metric,**describe(w,values)))
    if len(bounds)!=len(expected):
        raise ValueError("Unaccounted comparison")
    return bounds,channels


def run():
    bounds,channels = derive(data(records("R706_scores")),records("R706_changes"),
                             records("R706_origins"),records("R765_capacity"))
    paired = keyed(records("R707_effects",contrast="vs_control",measure="precision",mode="phy"),
                   "taxa","scope")
    for row in channels:
        if row["source"]=="all" and row["metric"]=="net":
            old = paired[str(row["taxa"]),row["scope"]]
            for f in ("mean","low","high"):
                check(old[f],row[f],f)
    table(HERE/"R766_bounds.tsv",bounds)
    table(HERE/"R766_channels.tsv",channels)


if __name__=="__main__":
    run()
