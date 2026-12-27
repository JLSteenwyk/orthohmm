"""R648: portable score lock from published compact tables, no raw files."""
import argparse
from math import isclose
from statistics import mean

from checkpoints import CHECKPOINTS, compose
from common import HERE, digest, read
from endpoint_tables import keyed, reconcile, values
from panel import ENDPOINTS, SOURCE, aggregate, load, rows, verify_table
from report import table

ARMS = ("OrthoHMM2-Seq", "OrthoHMM2-Phy")
TAGS = {"archive": "historical", "R002": "control", "R135": "recovery"}
NAMES = ("precision","recall","f1")
GOALS = dict(zip(ENDPOINTS, (.76,.95,.85,.75,.95), strict=True))
INPUTS = ("R134_scores.tsv", "R135_scores.tsv", "R135_intervals.tsv", "R138_frozen.json",
          "R222_ledger.tsv", "R273b_points.tsv", "R492_audit.tsv", "R493_methods.tsv",
          "R493_deltas.tsv")


def check(actual, expected):
    if isinstance(expected, (bool,str)):
        match = str(expected)==str(actual)
    else:
        match = isclose(float(actual),float(expected),abs_tol=2e-15,rel_tol=0)
    if not match:
        raise ValueError(("Contradictory result",actual,expected))


def inventory(audit):
    freeze = read(HERE/"R138_frozen.json")["app"]
    roster = keyed(rows(HERE/"R222_ledger.tsv"),"dataset","mode")
    screen = keyed(rows(HERE/"R135_scores.tsv"),"mode","endpoint")
    if len(roster)!=8 or len(screen)!=10 or len(audit)!=20:
        raise ValueError("Incomplete inventory")
    for (arm,mode,ep),r in audit.items():
        if arm!="recovery":
            continue
        receipt = roster[r["dataset"],mode]
        check(receipt["app"],freeze)
        for attr,key in (("proteins","genes"),("groups","orthogroups"),
                         ("singletons","singletons"),("membership","membership")):
            check(r[attr],receipt[key])
        if mode=="phy":
            check(r["pairs"],receipt["pairs"])
            check(r["predicted_cross_species_pairs"],receipt["packed_pairs"])
        for k in (*NAMES,"tp","fp","fn","added_tp","added_fp","lost_tp","removed_fp",
                  "cross_pairs","singletons","groups"):
            check(r[k],screen[mode,ep][k])


def paired(audit):
    delta = keyed(rows(HERE/"R493_deltas.tsv"),"mode","endpoint")
    limits = keyed(rows(HERE/"R135_intervals.tsv"),"mode","endpoint","quantity")
    for name in ARMS:
        mode = name[-3:].lower()
        for e in ENDPOINTS:
            a,b = (audit[tag,mode,e] for tag in ("control","recovery"))
            entry = delta.pop((mode,e))
            check(entry["positive_n"],reconcile(a,b))
            check(entry["product"],b["unit"])
            for k in ("retained_tp","retained_fp","added_tp","added_fp",
                      "lost_tp","removed_fp","marginal_precision"):
                check(entry[k],b[k])
            for k in NAMES:
                check(entry[k+"_original"],a[k])
                check(entry[k+"_recovery"],b[k])
                diff = float(b[k])-float(a[k])
                check(entry[k+"_delta"],diff)
                if e in ("TreeFam-A","VGNC"):
                    check(entry[k+"_low"],"NA")
                    check(entry[k+"_high"],"NA")
                else:
                    v = limits.pop((mode,e,k))
                    check(v["change"],diff)
                    check(entry[k+"_low"],v["low"])
                    check(entry[k+"_high"],v["high"])
    if delta or limits:
        raise ValueError("Unused comparison")


def panels():
    verify_table()
    audit = keyed(rows(HERE/"R492_audit.tsv"),"arm","mode","endpoint")
    inventory(audit)
    paired(audit)
    raw = keyed(rows(HERE/"R273b_points.tsv"),"panel","method","endpoint")
    sums = keyed(rows(HERE/"R493_methods.tsv"),"panel","configuration")
    result = {}
    for key,tag in TAGS.items():
        data = load()
        if tag!="historical":
            for name in ARMS:
                for ep in ENDPOINTS:
                    data[name][ep] = values(audit[tag,name[-3:].lower(),ep])
        stats = aggregate(data)
        for name,s in stats.items():
            expected = sums.pop((tag,name))
            for k,v in s.items():
                check(expected[k],v)
            check(expected["frontier_count"],sum(s[e+"_PR_frontier"] for e in ENDPOINTS))
            check(expected["higher_than_OF_Phy"],
                  sum(data[name][e][2]>data["OrthoFinder-Phy"][e][2] for e in ENDPOINTS))
            for e in ENDPOINTS:
                old = raw.pop((key,name,e))
                for a,b in zip(values(old),data[name][e],strict=True):
                    check(a,b)
                check(old["frontier"],s[e+"_PR_frontier"])
                check(old["rank"],s[e+"_rank"])
        result[tag] = data
    if sums or raw or compose(result["control"],CHECKPOINTS["R134-supported"])!=result["recovery"]:
        raise ValueError("Checkpoint drift")
    return result


def targets(data):
    stats = {k:aggregate(panel) for k,panel in data.items()}
    for m in ARMS:
        win = stats["recovery"][m]
        for name,arm in data.items():
            if name=="recovery":
                continue
            comp = stats[name][m]
            a,b = arm[m],data["recovery"][m]
            if any(b[e][0]<a[e][0] or b[e][2]<a[e][2] for e in ENDPOINTS):
                raise ValueError("Point regression")
            gains = [b[e][1]-a[e][1]>=.02 for e in ENDPOINTS]
            if (b["Three Kingdoms"][0]!=1 or sum(gains)<2 or not any(gains[:3]) or
                    win["mean_rank"]>=comp["mean_rank"] or win["mean_F1"]<=comp["mean_F1"]):
                raise ValueError("Substantial gain not demonstrated")
        for metric,goal in {**GOALS,"mean_F1":.85,"mean_rank":3.}.items():
            k = metric+"_F1" if metric in GOALS else metric
            value = win[k]
            higher = k!="mean_rank"
            margin = value-goal if higher else goal-value
            yield dict(configuration=m,metric=k,goal=goal,rule=">=" if higher else "<=",
                historical=stats["historical"][m][k],control=stats["control"][m][k],
                recovery=value,margin_to_goal=margin,met=margin>=0,
                OrthoFinder_Phy=stats["recovery"]["OrthoFinder-Phy"][k])


def summaries(data):
    ref = data["control"]
    final = data["recovery"]
    out,agg = [],[]
    for name,s in sorted(aggregate(final).items(),key=lambda kv:-kv[1]["mean_F1"]):
        for e in ENDPOINTS:
            p,r,f = final[name][e]
            a,b,c = ref[name][e]
            out.append(dict(experiment="R138",mode=name,benchmark=e,
                precision=p,recall=r,f1=f,d_precision=p-a,d_recall=r-b,d_f1=f-c,
                rank=s[e+"_rank"],frontier=s[e+"_PR_frontier"]))
        agg.append(dict(experiment="R138",mode=name,**{k:s[k] for k in
            ("mean_F1","primary_mean_F1","dataset_balanced_F1","mean_rank","primary_joint_frontier")}))
    return out,agg


def run(write=False):
    data = panels()
    long,short = summaries(data)
    files = {"R648_targets.tsv":list(targets(data)),
             "R648_inputs.tsv":[dict(asset=f,sha256=digest(HERE/f)) for f in INPUTS]+
                 [dict(asset=SOURCE.name,sha256=digest(SOURCE))]}
    for f,items in (("BENCHMARK_SUMMARY.tsv",long),("AGGREGATES.tsv",short)):
        previous = [r for r in rows(HERE/f) if r["experiment"]!="R138"]
        if len(previous)!=11*len(ARMS)*(len(ENDPOINTS) if items is long else 1):
            raise ValueError("Expected eleven pre-lock milestones")
        files[f] = previous+items
    for f,items in files.items():
        if write:
            table(HERE/f,items)
        if list(rows(HERE/f))!=[{k:str(v) for k,v in r.items()} for r in items]:
            raise ValueError(("Table mismatch",f))
    print("Verified 3 x 50 method-endpoint comparisons and 10 production contrasts.")


if __name__=="__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--write",action="store_true")
    run(p.parse_args().write)
