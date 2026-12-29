"""J047: check all proposals, control identities and the joint success conditions."""
import argparse
from collections import defaultdict
from statistics import mean

import numpy as np

import scope_project as study
from scope_project import ex,fit,gate,cases
import relationship_choice as prior
from relationship_choice import audit,review,reg,gates,PANELS
import gain_balance as balance
from common import timed,task_cpus
from joint_evidence import base,code,finish,sources,verify
from joint_scores import tab
from report import table


def paths(root,mode):
    return [*study.paths(root,mode),root/f"J046-{mode}"]


def driver():
    return {**study.driver(),**prior.driver(),**code(__file__,balance)}


def verify_selection(folder,d,bundle,plan,ledger):
    with np.load(ex.filename(folder,d.key,d.view),allow_pickle=False) as f:
        names = f["names"].tolist()
        group,event,accepted,index = (f[k] for k in ("groups","events","accept","blocks"))
    m = d.mode
    spec = gate.policies(m)
    prev,training,path = bundle
    ev,old,original = ex.sample(training,d.key,d.view,m)
    predictions = study.estimates(d,ev,path)
    if (names!=list(spec) or not np.array_equal(index,ev.blocks) or accepted.dtype!=bool
        or group.shape!=(len(names),len(d.group)) or event.shape!=(len(names),len(d.called))
        or accepted.shape!=(len(names),len(index))):
        raise ValueError("Incomplete scope assignments")
    blocks = gate.assignment.prepare(d,"linked")
    method = ex.selected.app.method(plan)
    scores = {k:ex.nest.read(ex.mix.score_file(q,d.key,d.view,k),len(d.called))
              for k,q in zip(("profile",method),prev,strict=True)}
    p = ex.project.method_scores(scores,plan["method"],len(d.called))
    weight = gate.assignment.opt.affinity(p,d.called,plan["t"],plan["b"])
    profile = {}
    labels = np.load(training/f"{d.key}-{d.view}-counts.npy",allow_pickle=False)
    movements = {}
    for j,name in enumerate(names):
        info = ledger.pop((d.key,d.view,name))
        rule = spec[name]
        mask = accepted[j]
        if not np.array_equal(mask,gate.decide(ev,predictions,rule)):
            raise ValueError("Risk test changed")
        cells = labels[mask]
        movements[name] = cells.sum(0),labels[~mask].sum(0)
        domains = [(index[mask],True),(index[~mask],False)]
        for chosen,use in domains:
            for i in chosen:
                b = blocks[i]
                if (not np.array_equal(group[j,b.members],(old if use else d.group)[b.members])
                        or not np.array_equal(event[j,b.index],original[b.index] if use
                                              else np.full(len(b.index),-2))):
                    raise ValueError("Partial or substituted scope")
        call = np.where(event[j]==-2,d.called,event[j]>=0)
        gain = (int(weight[call].sum())-int(weight[d.called].sum()))/gate.assignment.opt.SCALE
        reg.exact(info,dict(initial=len(mask),replaced=int(mask.sum()),rejected=int((~mask).sum()),
                            changed=int(cells.sum()),gain=gain))
        profile[name] = info
    selected = plan["policy"]
    profile[selected] = dict(key=d.key,view=d.view,mode=d.mode,method=plan["method"],
       scope=plan["scope"],t=plan["t"],b=plan["b"],replaced=len(index),
       gain=(int(weight[np.where(original==-2,d.called,original>=0)].sum())-
             int(weight[d.called].sum()))/gate.assignment.opt.SCALE)
    assignments = {selected:(old,original),**dict(zip(names,zip(group,event)))}
    return profile,assignments,movements,p


def checked(folder,obs,bundle,plan,ledger,prior_rows):
    d = obs.design
    profile,assignments,movements,p = verify_selection(folder,d,bundle,plan,ledger)
    policies = dict(R138=dict(method="none",b=0.,t=.5),**dict.fromkeys(assignments,plan))
    values = list(review.earlier.evaluate(obs,policies,assignments,profile,{plan["method"]:p}))
    for row in values[:2]:
        expected = prior_rows.pop((row["policy"],d.key,d.view))
        if any(str(v)!=expected[k] for k,v in row.items()):
            raise ValueError("Control or original nomination drift")
    def calls(name):
        e = assignments[name][1]
        return np.where(e==-2,d.called,e>=0)
    before = calls(plan["policy"])
    truth = ex.changes.member(d.code(),obs.truth)
    relative = []
    for row in values[2:]:
        name = row["policy"]
        result = review.delta(row,values[1],calls(name),before,truth)
        kept,denied = movements[name]
        # Relative to the full proposal, every declined call reverses direction.
        for a,count in [(row,kept),(result,denied[[2,3,0,1]])]:
            if any(a[k]!=v for k,v in zip(ex.ACTIONS,count,strict=True)):
                raise ValueError("Pair movements disagree with omitted edits")
        relative.append(result)
    return values,relative


def extra(main,strata):
    reasons = [] if main["eligible"] else main["exclusions"].split(",")
    values = [r for r in strata if r["stratum"]=="scale"]
    if len(values)!=2:
        raise ValueError("Missing rate comparison")
    main["min_rate_precision"] = min(r["d_precision"] for r in values)
    if not (main["d_f1"]>=.002 or (main["d_f1"]>0 and main["error_reduction"]>=.10)):
        reasons.append("effect")
    for k in ("min_rate_precision","min_rate_recall","d_gene_p","d_gene_r",
              "founder_d_precision","other_d_precision"):
        if main[k]<0:
            reasons.append(k)
    main.update(eligible=not reasons,exclusions=",".join(dict.fromkeys(reasons)) or "none")


def summarize(rows,label,absolute):
    keys = PANELS[label]
    views = cases.views(keys[0])
    if absolute:
        summary,strata,ci = review.panel(rows,label)
        extra(summary,strata)
    else:
        summary,strata,ci = gates.screen(rows,keys,views=views)
        for k in audit.GENES:
            for name in (k,"d_"+k):
                summary[name] = mean(r[name] for r in rows)
        del summary["decision"],summary["reasons"]
    total,effects = balance.summarize(rows,keys,views)
    for k in balance.CHANGES:
        if total[k]!=summary[k]:
            raise ValueError("Differing pair totals")
    return dict(panel=[summary],strata=strata,intervals=ci,totals=[total],effects=effects)


def tradeoff(mode,plans,by_name):
    comparison,best = [],[]
    for name,plan in plans.items():
        summaries = [by_name[name,label] for label in PANELS]
        reasons = [label+":"+entry["exclusions"] for label,entry in zip(PANELS,summaries)
                   if not entry["eligible"]]
        worst = min(s[k] for s in summaries for k in ("d_precision","d_recall"))
        effect = min(s["d_f1"] for s in summaries)
        order = (-worst,-effect,plan["model"] is not None,plan["veto"],name)
        if not reasons:
            best.append(order)
        comparison.append(dict(mode=mode,policy=name,eligible=not reasons,min_pr=worst,min_f1=effect,
                                exclusions=";".join(reasons) or "none"))
    return comparison,plans[min(best)[-1]] if best else None


def summarize_all(mode,plan,dest,results,absolute):
    grid = gate.policies(mode)
    controls = {"R138",plan["policy"]} if absolute else set()
    if set(results)!=set(grid)|controls:
        raise ValueError("Incomplete decision set")
    main,data = {},defaultdict(list)
    for name,observations in results.items():
        if (any(r["mode"]!=mode or r["policy"]!=name for r in observations)
                or [(r["key"],r["view"]) for r in observations]!=list(audit.WINDOWS)):
            raise ValueError("Unpaired cases")
        data["histories"].extend(observations)
        for label,keys in PANELS.items():
            rows = [r for r in observations if r["key"] in keys]
            parts = summarize(rows,label,absolute)
            main[name,label] = parts["panel"][0]
            for group,items in parts.items():
                data[group].extend(dict(mode=mode,policy=name,panel=label,**x) for x in items)
    ref = "R138" if absolute else "J039"
    for name,rows in data.items():
        table(dest/f"{ref}_{name}.tsv",rows)
    if absolute:
        ranks,winner = tradeoff(mode,grid,main)
        table(dest/"ranking.tsv",ranks)
        return winner


def run(mode):
    if task_cpus()!=1:
        raise ValueError("One thread per study")
    root = base()
    source,initial = sources(paths(root,mode)),driver()
    dest = root/f"J047-{mode}"
    dest.mkdir()
    clock,results,diff = {},defaultdict(list),defaultdict(list)
    with timed(clock,"sources"):
        folder = study.audit(root,mode)
        plan = ex.lock.decision(root,mode)
        route = study.routing(root,mode)
        ledger = reg.unique(tab(folder/"decisions.tsv"),("key","view","policy"))
        previous = reg.unique([r for r in tab(root/f"J039-{mode}/R138_histories.tsv")
                              if r["policy"] in ("R138",plan["policy"])],("policy","key","view"))
    for key in cases.KEYS:
        with timed(clock,key):
            for obs in cases.observed(root,key,mode):
                raw,relative = checked(folder,obs,route[key],plan,ledger,previous)
                for group,items in ((results,raw),(diff,relative)):
                    for row in items:
                        group[row["policy"]].append(row)
    with timed(clock,"summary"):
        nominated = summarize_all(mode,plan,dest,results,True)
        summarize_all(mode,plan,dest,diff,False)
    if (previous or ledger or sources(paths(root,mode))!=source or driver()!=initial):
        raise ValueError("Incomplete or changed decisions")
    finish(dest,clock,source,initial,mode=mode,proposal=plan,chosen=nominated)


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("mode",choices=cases.MODES)
    run(p.parse_args().mode)
