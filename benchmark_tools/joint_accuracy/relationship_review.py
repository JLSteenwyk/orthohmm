"""J039. Whole-history development comparison to R138 and the J024 winner."""
import argparse
from collections import defaultdict
from statistics import mean

import numpy as np

from common import task_cpus,timed
from joint_evidence import base,code,finish,sources,verify
from joint_scores import tab
from report import table
import relationship_project as project
from relationship_project import cases,fit,CONTROL
import mixed_lock as frozen
from mixed_review import earlier,registration as reg,gates,panel


def driver():
    return {**project.driver(),**frozen.driver(),**code(__file__)}


def paths(root,mode):
    return project.paths(root,mode)+[root/f"J038-{mode}",root/f"J024-{mode}",root/frozen.SELECTION]


def delta(record,previous,current,baseline,truth):
    if any(record[k]!=previous[k] for k in ("mode","key","view","scale","taxa","clustered")):
        raise ValueError("Nonpaired histories")
    row = dict(record)
    for prefix in ("","shared_","founder_","other_"):
        for k in gates.RATIOS:
            row[prefix+"d_"+k] = row[prefix+k]-previous[prefix+k]
    for k in frozen.audit.GENES:
        row["d_"+k] = row[k]-previous[k]
    add,drop = current&~baseline,baseline&~current
    row.update(added_tp=int((add&truth).sum()),added_fp=int((add&~truth).sum()),
               lost_tp=int((drop&truth).sum()),removed_fp=int((drop&~truth).sum()))
    if (previous["tp"]+row["added_tp"]-row["lost_tp"]!=row["tp"] or
            previous["fp"]+row["added_fp"]-row["removed_fp"]!=row["fp"] or
            previous["fn"]+row["lost_tp"]-row["added_tp"]!=row["fn"]):
        raise ValueError("Paired differences disagree")
    return {k:v for k,v in row.items() if k not in ("edits","d_fragmented","d_mixed")
            and not k.startswith("indirect_")}


def checked(folder,obs,ledger,reference,scores):
    d = obs.design
    spec = project.plans(d.mode)
    with np.load(folder/f"{d.key}-{d.view}.npz",allow_pickle=False) as f:
        names,groups,events = f["names"].tolist(),f["groups"],f["events"]
    if (names!=list(spec) or groups.shape!=(len(spec),len(d.group))
            or events.shape!=(len(spec),len(d.called))):
        raise ValueError("Incomplete grid")
    actual = dict(zip(names,zip(groups,events)))
    profile,values,called = {},{},{}
    truth = earlier.effects.member(d.code(),obs.truth)
    for name,plan in spec.items():
        r = ledger.pop((d.key,d.view,name))
        if any(str(plan[k])!=r[k] for k in
               ("mode","policy","method","scope","r","a","t","b","move","terms")):
            raise ValueError("Unexpected choice")
        profile[name] = r
        method = plan["method"]
        if method not in values:
            values[method] = project.method_scores(scores,method,len(d.called))
        result,e = actual[name]
        call = np.where(e==-2,d.called,e>=0)
        called[name] = call
        w = earlier.execute.opt.affinity(values[method],d.called,plan["t"],plan["b"])
        if (int(w[call].sum())-int(w[d.called].sum()))/earlier.execute.opt.SCALE!=float(r["gain"]):
            raise ValueError("Assignment score changed")
    plan = dict(R138=dict(method="none",b=0.,t=.5),**spec)
    rows = list(earlier.evaluate(obs,plan,actual,profile,values))
    for item in rows[:2]:
        old = reference.pop((item["policy"],d.key,d.view))
        if any(str(x)!=old[k] for k,x in item.items()):
            raise ValueError("J024 control results not reproduced")
    differences = [delta(row,rows[1],called[row["policy"]],called[CONTROL],truth) for row in rows[2:]]
    y = cases.ancestry.target(obs)
    stats = []
    for method,p in values.items():
        for target in (False,True):
            mask = d.called==target
            if mask.any():
                stats.append(dict(key=d.key,mode=d.mode,view=d.view,method=method,prior=int(target),
                                  n=int(mask.sum()),positives=int(y[mask].sum()),
                                  expected=float(p[mask].sum()),
                                  squared_error=float(np.square(y[mask]-p[mask]).sum())))
    return rows,differences,stats


def extra(summary):
    failures = []
    for metric in gates.RATIOS:
        if summary["d_"+metric]<=0:
            failures.append("mean_"+metric)
    if summary["d_gene_p"]<0:
        failures.append("gene_precision")
    if summary["d_f1"]<.001 and summary["error_reduction"]<.05:
        failures.append("effect")
    for metric in ("precision","recall"):
        if summary["min_rate_"+metric]<-.002:
            failures.append("rate_"+metric)
    return failures


def contrast(rows,label):
    keys = cases.D if label=="D" else cases.U
    summary,strata,ci = gates.screen(rows,keys,views=cases.views(keys[0]))
    for metric in ("precision","recall"):
        summary["min_rate_"+metric] = min(x["d_"+metric] for x in strata if x["stratum"]=="scale")
    for metric in frozen.audit.GENES:
        for k in (metric,"d_"+metric):
            summary[k] = mean(row[k] for row in rows)
    reasons = extra(summary)
    del summary["decision"],summary["reasons"]
    summary.update(eligible=not reasons,exclusions=",".join(reasons) or "none")
    return summary,strata,ci


def summarize(records,mode,compared):
    new = set(project.policies(mode))
    baseline = compared=="R138"
    if (compared not in ("R138","J024") or
            set(records)!=(new|{"R138",CONTROL} if baseline else new)):
        raise ValueError("Comparison missing")
    tables = dict(panel=[],strata=[],intervals=[],histories=[])
    for name,items in records.items():
        if ([(r["key"],r["view"]) for r in items]!=list(frozen.audit.WINDOWS)
                or any(r["mode"]!=mode or r["policy"]!=name for r in items)):
            raise ValueError("Unmatched history or mode")
        tables["histories"].extend(items)
        for label in ("D","U"):
            chosen = [r for r in items if r["key"].startswith(label)]
            result,detail,ci = (panel if baseline else contrast)(chosen,label)
            tag = dict(mode=mode,policy=name,panel=label)
            tables["panel"].append(dict(**tag,**result))
            tables["strata"].extend(dict(**tag,**x) for x in detail)
            tables["intervals"].extend(dict(**tag,**x) for x in ci)
    return tables


def rank(mode,absolute,relative):
    plans = project.policies(mode)
    a = reg.unique(absolute,("policy","panel"))
    b = reg.unique(relative,("policy","panel"))
    if len(a)!=2*(len(plans)+2) or len(b)!=2*len(plans):
        raise ValueError("Incomplete summaries")
    ranking,eligible = [],[]
    for name,plan in plans.items():
        failed = []
        for tag,src in (("R138",a),("J024",b)):
            for label in ("D","U"):
                row = src[name,label]
                if row["mode"]!=mode or not isinstance(row["eligible"],bool):
                    raise ValueError("Arm mismatch")
                if not row["eligible"]:
                    failed.append(f'{label}-{tag}:{row["exclusions"]}')
        worst = min(b[name,p][k] for p in ("D","U") for k in ("d_precision","d_recall"))
        weak = min(b[name,p]["d_f1"] for p in ("D","U"))
        if not failed:
            eligible.append((-worst,-weak,plan["terms"],plan["move"],name))
        ranking.append(dict(mode=mode,policy=name,min_pr=worst,min_f1=weak,
                terms=plan["terms"],move=plan["move"],eligible=not failed,
                reasons=";".join(failed) or "none"))
    return ranking,plans[min(eligible)[-1]] if eligible else None


def run(dest,mode):
    if task_cpus()!=1 or mode not in cases.MODES:
        raise ValueError("One CPU per review")
    root = base()
    data = paths(root,mode)
    source,initial = sources(data),driver()
    dest.mkdir()
    clock,records,changes,calibration = {},defaultdict(list),defaultdict(list),[]
    folder = root/f"J038-{mode}"
    with timed(clock,"audit"):
        project.check(folder,root,mode)
        if frozen.choice(root,mode)["policy"]!=CONTROL:
            raise ValueError("Unexpected previous choice")
        a,b = project.verify_scores(root,mode)
        ids = ("policy","key","view")
        ledger = reg.unique(tab(folder/"decisions.tsv"),("key","view","policy"))
        reference = reg.unique([r for r in tab(data[-2]/"histories.tsv")
                                if r["policy"] in ("R138",CONTROL)],ids)
    for k in cases.KEYS:
        with timed(clock,k):
            for obs in cases.observed(root,k,mode):
                scores = fit.scores(root,a,b,obs.design)
                raw,rel,stats = checked(folder,obs,ledger,reference,scores)
                for items,target in ((raw,records),(rel,changes)):
                    for row in items:
                        target[row["policy"]].append(row)
                calibration.extend(stats)
    with timed(clock,"summarize"):
        before = summarize(records,mode,"R138")
        after = summarize(changes,mode,"J024")
        ranks,winner = rank(mode,before["panel"],after["panel"])
        for tag,rows in (("R138",before),("J024",after)):
            for key,items in rows.items():
                table(dest/f"{tag}_{key}.tsv",items)
        table(dest/"ranks.tsv",ranks)
        table(dest/"calibration.tsv",calibration)
    if ledger or reference or sources(data)!=source or driver()!=initial:
        raise ValueError("Coverage or inputs changed")
    finish(dest,clock,source,initial,mode=mode,chosen=winner)


if __name__=="__main__":
    args = argparse.ArgumentParser(description=__doc__)
    args.add_argument("output")
    args.add_argument("mode",choices=cases.MODES)
    cfg = args.parse_args()
    run(base()/cfg.output,cfg.mode)
