"""Audit eligible screens and give descriptive, not prospective, limits."""
import argparse
from collections import defaultdict
from statistics import mean

from common import HERE,digest
from panel import aggregate,rank,frontier
import tradeoffs as dev
from tradeoffs import ENDPOINTS,rows,table,point

GOALS = dict(zip(ENDPOINTS,(.76,.95,.85,.75,.95),strict=True))
NAME = "OrthoHMM2-"


def classify(t,controls,values):
    name = NAME+t["mode"].title()
    panel = {**controls["selected"],name:values}
    # Same ranks as panel.aggregate, but compute just the focal arm.
    ranks = [rank([v[e][2] for v in panel.values()],values[e][2]) for e in ENDPOINTS]
    t["mean_rank"] = mean(ranks)
    t["primary_joint"] = frontier({k:tuple(v[e][2] for e in ENDPOINTS[:3])
                                  for k,v in panel.items()},name)
    t["pr_count"] = sum(frontier({k:v[e][:2] for k,v in panel.items()},name) for e in ENDPOINTS)
    t["targets"] = sum(values[e][2]>=threshold for e,threshold in GOALS.items())
    t["beats_of"] = sum(values[e][2]>panel["OrthoFinder-Phy"][e][2] for e in ENDPOINTS)
    t["beats_all"] = t["mean_F1"]>max(mean(a[2] for a in v.values()) for k,v in panel.items() if k!=name)
    t["min_dr_selected"] = min(values[e][1]-controls["selected"][name][e][1] for e in ENDPOINTS)
    t["initial_point"] = t["pass_canonical"] and t["pass_historical"]
    t["initial_substantial"] = t["initial_point"] and dev.accept(controls["canonical"][name],values)["substantive"]
    return t


def registered(source="R482",last=481):
    dev_rows = list(rows(HERE/f"{source}_sources.tsv"))
    index = {r["screen"]:r for r in dev_rows}
    old = list(rows(HERE/"R244_sources.tsv"))
    if (len(old)!=77 or sum(int(r["arms"]) for r in old)!=6786 or
            len(index)!=len(dev_rows) or any(index[r["screen"]]!=r for r in old)):
        raise ValueError("Inconsistent historical source")
    if last>481:
        checkpoint=list(rows(HERE/"R482_sources.tsv"))
        if len(checkpoint)!=117 or any(index[r["screen"]]!=r for r in checkpoint):
            raise ValueError("Missing R482 trials")
    excluded = []
    registry = {r["id"]:r for r in rows(HERE/"EXPERIMENTS.tsv")}
    screens = {f.stem.split("_")[0] for f in HERE.glob("R*_screen.tsv") if int(f.stem[1:4])<=last}
    if screens-set(index)!=dev.SIMULATION_ONLY|{"R195"} or not set(index)<=screens:
        raise ValueError("Missing source")
    for p in sorted(HERE.glob("R*_scores.tsv")):
        label = p.stem.split("_")[0]
        if int(label[1:4])>last or label in index:
            continue
        meta = registry[label if label in registry else label[:4]]
        endpoints = {r.get("endpoint","NA") for r in rows(p)}
        excluded.append(dict(source=label,roster=meta["dataset"],decision=meta["decision"],
                             endpoints=";".join(sorted(endpoints)),scores_sha=digest(p)))
    for k in sorted(dev.SIMULATION_ONLY):
        p = HERE/(k+"_screen.tsv")
        excluded.append(dict(source=k+"_screen",roster=registry[k]["dataset"],decision="simulation only",
                             endpoints="non-matched",scores_sha=digest(p)))
    return dev_rows,excluded


def decisions(inputs,controls):
    for record in inputs:
        label = record["screen"]
        if any(digest(HERE/(label+"_"+t+".tsv"))!=record[t+"_sha"] for t in ("scores","screen")):
            raise ValueError("Unverified input: "+label)
        items = list(dev.trials(label,controls["canonical"],controls["selected"]))
        if len(items)!=int(record["arms"]):
            raise ValueError("Missing screen rows")
        for mode,k,values in items:
            t = point(record["scope"],label,mode,k,values,controls)
            yield classify(t,controls,values)


def summary(scope,mode,tag,items):
    # ALL scalar claims about an actual policy refer to one globally applied rule.
    base = dict(scope=scope,mode=mode,filter=tag,rows=len(items))
    if not items:
        return base,[]
    best = min(items,key=lambda t:(-t["mean_F1"],t["mean_rank"],t["run"],t["experiment"]))
    names = [e+"_"+k for e in ENDPOINTS for k in ("precision","recall")]
    goals = []
    for e in ENDPOINTS:
        key = e+"_f1"
        top = min(items,key=lambda t:(-t[key],t["run"],t["experiment"]))
        goals.append(dict(**base,endpoint=e,threshold=GOALS[e],highest=top[key],
                 precision=top[e+"_precision"],recall=top[e+"_recall"],
                 example=top["run"],policy=top["experiment"],at_goal=sum(t[key]>=GOALS[e] for t in items),
                 above_selected=sum(t[key]>t["ref_f_"+e] for t in items)))
    ceiling = mean(r["highest"] for r in goals)
    incompatible = ceiling-best["mean_F1"]
    if incompatible<0:
        raise ValueError("Impossible envelope")
    return dict(**base,vectors=len({tuple(t[k] for k in names) for t in items}),
                max_mean_f1=best["mean_F1"],example=best["run"],rule=best["experiment"],
                mean_rank_here=best["mean_rank"],min_dp_here=best["min_dp_selected"],
                min_dr_here=best["min_dr_selected"],min_df_here=best["min_df_selected"],
                primary_here=best["primary_F1"],balanced_here=best["balanced_F1"],
                theoretical_envelope=ceiling,unmatched_gain=incompatible,
                highest_primary=max(t["primary_F1"] for t in items),
                highest_balanced=max(t["balanced_F1"] for t in items),
                best_rank=min(t["mean_rank"] for t in items),
                max_better_than_of=max(t["beats_of"] for t in items),
                max_pr_memberships=max(t["pr_count"] for t in items),
                primary_joint=sum(t["primary_joint"] for t in items),
                beat_all=sum(t["beats_all"] for t in items),
                reached_mean=sum(t["mean_F1"]>=.85 for t in items),
                reached_rank=sum(t["mean_rank"]<=3 for t in items),
                reached_all_five=sum(t["targets"]==5 for t in items)),goals


def run(source="R482",last=481,dest="R483"):
    base = dev.baseline_panel()
    frozen = dev.compose(base,dev.CHECKPOINTS["R134-supported"])
    controls = dict(canonical=base,historical=dev.load(),selected=frozen)
    inputs,excluded = registered(source,last)
    by,covered = defaultdict(list),set()
    for t in decisions(inputs,controls):
        mode = t["mode"]
        name = NAME+mode.title()
        for e,(p,r,f) in frozen[name].items():
            t["ref_f_"+e] = f
        block = t["scope"],mode
        if block not in covered:
            check = aggregate({**frozen,name:{e:tuple(t[e+"_"+m] for m in dev.FIELDS) for e in ENDPOINTS}})[name]
            if (t["mean_rank"]!=check["mean_rank"] or t["primary_joint"]!=check["primary_joint_frontier"]
                or t["pr_count"]!=sum(check[e+"_PR_frontier"] for e in ENDPOINTS)):
                raise ValueError("Unexpected rank")
            covered.add(block)
        by[block].append(t)
        if t["scope"]!="qfo_conditional":
            by["all_complete",mode].append(t)
    counts = {(r["scope"],r["mode"]):r for r in rows(HERE/f"{source}_counts.tsv")}
    if set(counts)!=covered:
        raise ValueError("Different cohorts")
    data,targets,leaders = [],[],[]
    for (s,m),part in sorted(by.items()):
        if s!="all_complete":
            current = counts[s,m]
            if (int(current["policies"])!=len(part) or int(current["point_pass"])!=sum(t["pass_all"] for t in part)
                    or int(current["above_gate"])!=sum(t["advance_points_only"] for t in part)):
                raise ValueError("Retrospective gate mismatch")
        for tag,test in [
            ("any",lambda t:True),("initial_point",lambda t:t["initial_point"]),
            ("initial_plus_recall",lambda t:t["initial_substantial"]),
            ("all_point",lambda t:t["pass_all"]),
            ("all_plus_recall",lambda t:t["pass_all"] and t["min_dr_selected"]>=0),
            ("advance_effect_only",lambda t:t["advance_points_only"])]:
            keep = [t for t in part if test(t)]
            row,details = summary(s,m,tag,keep)
            data.append(row)
            targets.extend(details)
        if s=="all_complete":
            groups = defaultdict(list)
            for t in part:
                groups[t["run"]].append(t)
            for k,entries in sorted(groups.items()):
                passed = [t for t in entries if t["pass_all"]]
                for tag,items in (("any",entries),("all_point",passed)):
                    if items:
                        win = min(items,key=lambda t:(-t["mean_F1"],t["mean_rank"],t["experiment"]))
                        leaders.append(dict(source=k,filter=tag,choices=len(items),**win))
    for label,items in (("limits",data),("targets",targets),("leaders",leaders),("outside",excluded)):
        table(HERE/(dest+"_"+label+".tsv"),items)


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--updated",action="store_true",help="Include R489 and R495")
    if p.parse_args().updated:
        run("R512",495,"R513")
    else:
        run()
