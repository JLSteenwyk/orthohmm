"""R757. Separate changes in gene families, guides, and pair retention rules."""
from itertools import product
from math import fsum

from common import HERE
from endpoint_tables import keyed
from expansion_summary import A,B,C,D,CROSS,M,SITES,item
from report import table
from validation_register import records,check


STAGES = ("events","root_only","delivered")
METRICS = (*M,"tp","fp","fn")
RUNS = ("R660","R663","R664","R661")


def verify(row,baseline):
    n,kept,pub,detached,nested,outer,before,after = [int(row[k]) for k in (
        "event_pairs","root_only_pairs","delivered_pairs","removed_by_detachment",
        "nested_uncertain","outside_delivered_roots","event_roots","delivered_roots")]
    if (min(kept,pub,before)<1 or min(detached,nested,outer)<0 or
            not 0<=int(row["spanning_families"])<=int(row["trees"])<=int(row["families"])
            or n-kept!=nested or after<before
            or int(baseline["groups"])!=after or int(baseline["predicted_cross_species_pairs"])!=pub
            or row["source_sha"]!=baseline["source_sha"] or int(baseline["pairs_outside_final_groups"])!=outer):
        raise ValueError("Inconsistent reconstruction")
    if row["cell"] in (A,B):
        if n!=pub or outer!=nested or detached!=0 or before!=after or row["event_hash"]!=row["delivered_hash"]:
            raise ValueError("Unexpected filter")
    elif row["cell"] not in (C,D) or outer or kept-detached!=pub:
        raise ValueError("Changed expanded pair counts")
    for k0,k1,equal in (("event_hash","root_hash",kept==n),("delivered_hash","root_hash",pub==kept)):
        if (row[k0]==row[k1])!=equal:
            raise ValueError("Inconsistent packed keys")


def decompose(native,matched):
    a,b,c,d = matched
    first,last = a-native[0],native[-1]-d
    family,guide = ((c-a)+(d-b))/2,((b-a)+(d-c))/2
    delta = native[-1]-native[0]
    check(fsum([first,family,guide,last]),delta,"policy total")
    return dict(joint=delta,root_filter=first,family_first=c-a,family_last=d-b,
                family=family,guide_first=b-a,guide_last=d-c,guide=guide,
                interaction=(d-c)-(b-a),satellite=last)


def audit(ds,ep):
    panel = keyed(records("R756_scores",dataset=ds,endpoint=ep),"cell","layer")
    raw = keyed(records("R665_cells",dataset=ds,endpoint=ep),"cell")
    if set(panel)!=set(product(CROSS,STAGES)) or set(raw)!={(k,) for k in CROSS}:
        raise ValueError("Incomplete policy")
    for k,job in zip(CROSS,RUNS,strict=True):
        stage = item(ds,"R756_policy",cell=k)
        if stage["arm"]!=job or stage["source_sha"]!=item(ds,job+"_jobs")["sha256"]:
            raise ValueError("Wrong source")
        verify(stage,raw[k,])
    for metric in METRICS:
        def vector(layer):
            return [float(panel[k,layer][metric]) for k in CROSS]
        emitted,matched,events = map(vector,("delivered","root_only","events"))
        for k,x in zip(CROSS,emitted,strict=True):
            check(x,raw[k,][metric],metric)
        for i in range(4):
            if i<2:
                check(emitted[i],events[i],metric)
            if ds!="qfo":
                check(events[i],matched[i],metric)
            if ds=="qfo" and metric in ("tp","fp","fn"):
                sign = -1 if metric=="fn" else 1
                if (sign*(events[i]-matched[i])<0 or
                        (i>=2 and sign*(matched[i]-emitted[i])<0)):
                    raise ValueError("Not a subset")
        source = item(ds,"R665_effects",endpoint=ep,measure=metric)
        reference = decompose(emitted,emitted)
        for f in ("family","guide"):
            check(reference[f],source[f],f)
        yield dict(dataset=ds,endpoint=ep,metric=metric,**decompose(emitted,matched),
                   native_family=reference["family"],native_guide=reference["guide"],
                   event_change=events[3]-events[0],matched_change=matched[3]-matched[0])


def run():
    metrics = [row for ds in SITES for ep in SITES[ds] for row in audit(ds,ep)]
    table(HERE/"R757_effects.tsv",metrics)


if __name__=="__main__":
    run()
