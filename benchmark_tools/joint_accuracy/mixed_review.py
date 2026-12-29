"""J024. Verify all edits, compare on D and U separately, record all exclusions."""
import argparse
from collections import defaultdict
from statistics import mean

import numpy as np

import mixed_project as project
from mixed_project import risk,cases,study
from common import task_cpus,timed
from joint_evidence import base,code,finish,sources
from joint_scores import tab
from report import table
import ancestry_readback as earlier
import development_selection as registration
import joint_gates as gates


def driver():
    return {**project.driver(),**code(__file__,earlier,earlier.groups,earlier.effects,
                        earlier.check,gates,registration)}


def check_direction(d,blocks,original,after,p,row):
    """Verify a guarded proposal as a subset of its unguarded sibling."""
    a,e = original
    b,f = after
    guard = row["guard"]
    for block in blocks:
        subset = block.index
        old,new = d.called[subset],e[subset]>=0
        accepted = (e[subset]!=-2).any()
        if accepted:
            for take,is_add in ((subset[new&~old],True),(subset[old&~new],False)):
                if not len(take):
                    continue
                scores = p[take]
                avg = risk.fsum(scores)/len(take)
                if is_add:
                    accepted &= min(scores)>=.10 and avg>=guard
                else:
                    accepted &= max(scores)<=.90 and 1.-avg>=guard
        ref,events = (a,e[subset]) if accepted else (d.group,np.full(len(subset),-2))
        if not (np.array_equal(ref[block.members],b[block.members]) and
                np.array_equal(events,f[subset])):
            raise ValueError("A guarded decision is inconsistent")


def checked(folder,obs,ledger,scores):
    d = obs.design
    spec = risk.policies(d.mode)
    file = folder/f"{d.key}-{d.view}.npz"
    with np.load(file,allow_pickle=False) as f:
        names,groups,events = f["names"].tolist(),f["groups"],f["events"]
    if (names!=list(spec) or groups.shape!=(len(spec),len(d.group))
            or events.shape!=(len(spec),len(d.called))):
        raise ValueError("History coverage changed")
    actual = dict(zip(names,zip(groups,events)))
    profile = {}
    methods = {m:risk.evidence(scores,d.called,m) for m in risk.METHODS}
    blocks = risk.rules.prepare(d,"linked")
    for name,row in spec.items():
        saved = ledger.pop((d.key,d.view,name))
        if (any(saved[k]!=str(x) for k,x in row.items()) or
                int(saved["initial"])!=int(saved["rejected"])+int(saved["replaced"])):
            raise ValueError("Different proposal record")
        profile[name] = saved
        if row["guard"]:
            sibling = name.rsplit("_",1)[0]+"_g00"
            check_direction(d,blocks,actual[sibling],actual[name],methods[row["method"]],row)
    plan = dict(R138=dict(method="none",b=0.,t=.5),**spec)
    rows = list(earlier.evaluate(obs,plan,actual,profile,methods))
    registration.exact(rows[0],{k:obs.status[k] for k in ("tp","fp","fn","precision","recall","f1")})
    return rows


def panel(rows,source):
    if source not in ("D","U"):
        raise ValueError("Not a development panel")
    d = source=="D"
    keys = cases.D if d else cases.U
    summary,strata,ci = gates.screen(rows,keys,views=cases.views(keys[0]))
    for k in ("gene_p","gene_r","gene_f1","d_gene_p","d_gene_r","d_gene_f1"):
        summary[k] = mean(r[k] for r in rows)
    for k in ("edits",*["indirect_"+k for k in registration.ADJUST]):
        summary[k] = sum(r[k] for r in rows)
    rates = [r for r in strata if r["stratum"]=="scale"]
    if len(rates)!=2:
        raise ValueError("Two shift regimes required")
    if d:
        state,reason = registration.decision("J024",rows[0]["mode"],"mix",summary,strata)
        failures = [] if state=="eligible" else reason.split(",")
    else:
        failures = ["mean_"+k for k in ("precision","recall") if summary["d_"+k]<=0]
        if summary["founder_d_precision"]<0:
            failures.append("ancestral_precision")
        for k in ("precision","f1"):
            summary["min_d_"+k] = min(r["d_"+k] for r in rates)
            if summary["min_d_"+k]<0:
                failures.append("rate_"+k)
    if summary["d_gene_p"]<0:
        failures.append("gene_precision")
    summary["min_rate_recall"] = min(r["d_recall"] for r in rates)
    if summary["min_rate_recall"]<-.002:
        failures.append("rate_recall")
    del summary["decision"],summary["reasons"]
    summary.update(eligible=not failures,exclusions=",".join(failures) or "none")
    return summary,strata,ci


def compare(mode,records):
    spec = risk.policies(mode)
    if set(records)!=set(spec)|{"R138"}:
        raise ValueError("Unexpected policy set")
    result,detail,intervals,ranks = [],[],[],[]
    for name,rows in records.items():
        if any(r["mode"]!=mode or r["policy"]!=name for r in rows):
            raise ValueError("Unpaired policies")
        by_panel = {}
        for label in ("D","U"):
            chosen = [r for r in rows if r["key"].startswith(label)]
            main,strata,ci = panel(chosen,label)
            tag = dict(mode=mode,policy=name,panel=label)
            by_panel[label] = main
            result.append(dict(**tag,**main))
            detail.extend(dict(**tag,**r) for r in strata)
            intervals.extend(dict(**tag,**r) for r in ci)
        if len(rows)!=sum(len(cases.views(k)) for k in cases.KEYS):
            raise ValueError("Incomplete development trial")
        if name=="R138":
            continue
        reasons = ["diagnostic"] if not spec[name]["eligible"] else []
        for k,row in by_panel.items():
            if not row["eligible"]:
                reasons.append(f'{k}:{row["exclusions"]}')
        ranks.append(dict(mode=mode,policy=name,method=spec[name]["method"],
            worst_p=min(s["min_d_precision"] for s in by_panel.values()),
            worst_f1=min(s["d_f1"] for s in by_panel.values()),
            eligible=not reasons,reasons=";".join(reasons) or "none"))
    return result,detail,intervals,ranks


def preference(row):
    return -float(row["worst_p"]),-float(row["worst_f1"]),risk.METHODS.index(row["method"]),row["policy"]


def select(mode,rows):
    if {r["policy"] for r in rows}!=set(risk.policies(mode)) or len(rows)!=39:
        raise ValueError("Incomplete selection")
    if any(r["mode"]!=mode or not isinstance(r["eligible"],bool) for r in rows):
        raise ValueError("Inconsistent selection")
    feasible = [r for r in rows if r["eligible"]]
    return risk.policies(mode)[min(feasible,key=preference)["policy"]] if feasible else None


def inputs(root,mode):
    return study.paths(root,mode)+[root/f"J023-{mode}"]


def run(dest,mode):
    if mode not in cases.MODES or task_cpus()!=1:
        raise ValueError("Invalid scoring request")
    root = base()
    data = inputs(root,mode)
    initial,source = driver(),sources(data)
    folder = data[-1]
    project.check(folder,root,mode)
    held = study.folds(root,mode)
    ledger = registration.unique(tab(folder/"decisions.tsv"),("key","view","policy"))
    clock,records = {},defaultdict(list)
    dest.mkdir()
    for k in cases.KEYS:
        with timed(clock,k):
            for obs in cases.observed(root,k,mode):
                scores = study.scores(root,held,obs.design)
                for item in checked(folder,obs,ledger,scores):
                    records[item["policy"]].append(item)
    tables = compare(mode,records)
    chosen = select(mode,tables[-1])
    for name,rows in zip(("panel","strata","intervals","ranks"),tables):
        table(dest/f"{name}.tsv",rows)
    table(dest/"histories.tsv",[r for group in records.values() for r in group])
    if ledger or driver()!=initial or sources(data)!=source:
        raise ValueError("Changed evaluation inputs")
    finish(dest,clock,source,initial,mode=mode,chosen=chosen)


if __name__=="__main__":
    args = argparse.ArgumentParser(description=__doc__)
    args.add_argument("output")
    args.add_argument("mode",choices=cases.MODES)
    cfg = args.parse_args()
    run(base()/cfg.output,cfg.mode)
