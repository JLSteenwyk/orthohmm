"""R672. Stage accounting for R654; pooled pair *counts*, not case-weighted scores."""
from collections import Counter

from common import HERE
from endpoint_tables import keyed
from panel import rows
from report import table


GROUPS = {
    "truth":range(8),
    "control_missed":(0,1,2,3),
    "recovery_missed":(0,1,4,5),
    "peer_only_vs_recovery":(1,5),
    "both_missed":(0,4),
    "gained":(2,3),
    "lost":(4,5),
    "recovery_only_vs_peer":(2,6),
}
DETAIL = ("count present eligible shared four usable shortlist selected positive_score significant "
          "bidirectional top reciprocal would_pass edge saved_edge connected co_seed expanded").split()
LAST = ("last_co_candidate last_split_after_component last_direct_hit_disconnected "
        "last_outside_filter_significant_if_scored last_selected_not_significant "
        "last_weak_and_filtered").split()
CODES = [f"true_{i:03b}" for i in range(8)]


def validate(r,expected):
    z = {k:int(r[k]) for k in DETAIL+LAST}
    n = z["count"]
    if (not n==expected==z["eligible"]==z["present"] or
            any(not 0<=v<=n for v in z.values()) or sum(z[k] for k in LAST)!=n):
        raise ValueError("Invalid partition")
    if not (z["shared"]>=z["four"]>=z["usable"]>=z["shortlist"]>=z["selected"]
            >=z["positive_score"]>=z["significant"]>=z["bidirectional"]>=z["reciprocal"]
            and z["significant"]>=z["top"]>=z["reciprocal"]
            and z["significant"]>=z["edge"] and z["connected"]>=z["saved_edge"]
            and z["expanded"]>=z["co_seed"] and z["would_pass"]>=z["significant"]):
        raise ValueError("Incompatible margins")
    opportunity = z["expanded" if r["mode"]=="phy" else "co_seed"]
    if (opportunity!=z["last_co_candidate"] or z["last_split_after_component"]>z["connected"]
        or z["last_direct_hit_disconnected"]>z["significant"] or
        z["last_outside_filter_significant_if_scored"]>z["would_pass"]-z["significant"]):
        raise ValueError("Incompatible opportunity assignment")
    return z


def load():
    keys = ("phase","condition","seed")
    files = keyed(rows(HERE/"R671_inputs.tsv"),*keys)
    records = keyed(rows(HERE/"R671_margins.tsv"),*keys,"mode","state")
    joint = keyed(rows(HERE/"R653_overlap.tsv"),*keys,"mode")
    if len(files)!=80 or len(records)!=1280 or len(joint)!=160:
        raise ValueError("Incomplete diagnostic matrix")
    data = {}
    for key,meta in files.items():
        totals = []
        for mode in ("seq","phy"):
            states = joint.pop(key+(mode,))
            if (meta["truth"]!=states["truth"] or meta["inputs"]!=states["input_digest"]
                    or meta["dataset"]!=meta["phase"]):
                raise ValueError("Incorrect case")
            history = []
            for code in CODES:
                r = records.pop(key+(mode,code))
                if r["dataset"]!=meta["phase"]:
                    raise ValueError("Different replay phase")
                history.append(validate(r,int(states[code])))
            t = {k:sum(z[k] for z in history) for k in DETAIL}
            if t["count"]!=int(meta["positives"]):
                raise ValueError("Missing positive")
            totals.append(t)
            data[key+(mode,)]=history
        if totals[0]!=totals[1]:
            raise ValueError("Mode-dependent early trace")
    return data


def aggregate(data,target):
    states = [Counter() for _ in CODES]
    phase,mode,subset = (target[k] for k in ("panel","mode","condition"))
    used = set()
    for (p,c,s,m),history in data.items():
        if p==phase and m==mode and subset in ("all",c):
            used.add((c,s))
            for i,row in enumerate(history):
                states[i].update(row)
    if (len(used)!=int(target["seeds"])*int(target["conditions"]) or
            any(int(target[k])!=states[i]["count"] for i,k in enumerate(CODES))):
        raise ValueError("Different truth totals from R654")
    for name,bits in GROUPS.items():
        z = {k:sum(states[i][k] for i in bits) for k in DETAIL+LAST}
        yield dict(panel=phase,mode=mode,condition=subset,group=name,cases=len(used),
                   **z,unobserved_passing_direction=z["would_pass"]-z["significant"],
                   neither_direction_significant=z["count"]-z["would_pass"])


def result():
    data = load()
    targets = keyed(rows(HERE/"R654_shared.tsv"),"panel","mode","condition")
    if len(targets)!=22:
        raise ValueError("Missing comparator cells")
    return [row for target in targets.values() for row in aggregate(data,target)]


def run():
    table(HERE/"R672_losses.tsv",result())


if __name__=="__main__":
    run()
