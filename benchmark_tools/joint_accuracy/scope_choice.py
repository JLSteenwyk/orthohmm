"""J047. Independently reconstruct eligibility, paired effects and the single nomination."""
from collections import defaultdict
from statistics import mean

import numpy as np

from common import task_cpus,timed,write
from joint_evidence import base,code,finish,sources,verify
from joint_scores import tab
from report import table
import scope_review as review
from scope_review import audit,balance,prior,study,reg,gates,PANELS,gate,cases,fit


SELECTION = "J047-selection"


def paths(root):
    return audit.paths(root)+[root/f"J047-{m}" for m in cases.MODES]


def driver():
    return {**review.driver(),**code(__file__)}


def independent(rows,which):
    summary = audit.independent(rows,which=="D")
    rates = {r["scale"] for r in rows}
    if len(rates)!=2:
        raise ValueError("Missing rate group")
    s = min(mean(r["d_precision"] for r in rows if r["scale"]==rate) for rate in rates)
    summary["min_rate_precision"] = s
    eligible = (summary["eligible"]=="True" and min(s,summary["min_rate_recall"],
                summary["other_d_precision"],summary["d_gene_r"])>=0
                and (summary["d_f1"]>=.002 or (summary["d_f1"]>0 and summary["error_reduction"]>=.1)))
    summary["eligible"] = str(eligible)
    return summary


def check(folder,mode,source,keys,label,records):
    tag = keys[0]
    views = cases.views(keys[0])
    names = ("policy","panel")
    for name,extra in (("panel",()),("intervals",("metric",)),("totals",()),("effects",("metric",))):
        key = (source,name)
        if key not in records:
            records[key] = reg.unique(tab(folder/f"{source}_{name}.tsv"),names+extra)
    def get(kind,*args):
        info = records[source,kind].pop((label,tag[0],*args))
        if info["mode"]!=mode:
            raise ValueError("Wrong comparison")
        return info
    rows = [v for v in records[source,"decoded"][label] if v["key"] in keys]
    if source=="R138":
        summary = independent(rows,tag[0])
    else:
        summary = gates.summary(rows)
        for k in audit.GENES:
            for metric in (k,"d_"+k):
                summary[metric] = mean(r[metric] for r in rows)
    reg.exact(get("panel"),summary)
    for ci in gates.paired(rows,keys,views):
        reg.exact(get("intervals",ci["metric"]),ci)
    total,extra = balance.summarize([dict(r,policy=label) for r in rows],keys,views)
    reg.exact(get("totals"),{k:v if v is not None else "NA" for k,v in total.items()})
    for ci in extra:
        reg.exact(get("effects",ci["metric"]),ci)
    return summary


def estimate(root,mode):
    rows = defaultdict(list)
    for i in range(4):
        folder = fit.confirm(root,i,mode)
        incoming = list(tab(folder/"calibration.tsv"))
        indexed = reg.unique(incoming,("weight","key","view","bucket"))
        count = 0
        for name in fit.WEIGHTS:
            for key in fit.mix.partition(i)[1]:
                for view in cases.views(key):
                    raw = indexed[name,key,view,"-1"]
                    bins = [indexed[name,key,view,str(j)] for j in range(10)
                            if (name,key,view,str(j)) in indexed]
                    count+=1+len(bins)
                    for field in ("n","clean","predicted","sse","sse_prevalence","sse_abstain","links"):
                        if not np.isclose(sum(float(r[field]) for r in bins),float(raw[field]),
                                          rtol=1e-13,atol=1e-13):
                            raise ValueError("Calibration accounting")
                    rows[name,key[0]].append(raw)
        if count!=len(incoming):
            raise ValueError("Unregistered calibration")
    for (name,label),raw in rows.items():
        n = sum(int(r["n"]) for r in raw)
        if not n:
            raise ValueError("No proposed revisions")
        values = {k:sum(float(r[k]) for r in raw)/n for k in ("clean","predicted","sse","sse_prevalence","sse_abstain")}
        yield dict(mode=mode,panel=label,weight=name,edits=n,**values)


def examine(root,mode,controls):
    folder = root/f"J047-{mode}"
    seal = verify(folder)
    prop = study.ex.lock.decision(root,mode)
    original = prop["policy"]
    if (seal["mode"]!=mode or seal["source"]!=sources(review.paths(root,mode))
            or seal["driver"]!=review.driver() or seal["proposal"]!=prop):
        raise ValueError("Changed decisions or nominee")
    ranks = reg.unique(tab(folder/"ranking.tsv"),("policy",))
    panel = reg.unique(tab(root/f"J039-{mode}/R138_panel.tsv"),("policy","panel"))
    spec = gate.policies(mode)
    raw,delta = [reg.unique(tab(folder/f"{tag}_histories.tsv"),("policy","key","view"))
                 for tag in ("R138","J039")]
    if len(raw)!=26*len(audit.WINDOWS) or len(delta)!=24*len(audit.WINDOWS):
        raise ValueError("Missing trials")
    universe = {"R138":{}, "J039":{}}
    data = {(k,"decoded"):v for k,v in universe.items()}
    out,ranking = [],[]
    for name in ("R138",original,*spec):
        universe["R138"][name] = [dict(audit.decode(raw[name,k,v],mode,controls,raw["R138",k,v]),
                  policy=name) for k,v in audit.WINDOWS]
        if name in spec:
            universe["J039"][name] = [dict(prior.compare(raw[name,k,v],raw[original,k,v],delta[name,k,v]),
                  policy=name) for k,v in audit.WINDOWS]
        take = True
        row = dict(mode=mode,policy=name)
        for label,keys in PANELS.items():
            scores = check(folder,mode,"R138",keys,name,data)
            diff = check(folder,mode,"J039",keys,name,data) if name in spec else None
            take &= scores["eligible"]=="True"
            old = panel[prior.CONTROL,label]
            for k,abbr in zip(gates.RATIOS,("p","r","f"),strict=True):
                row[label+"_"+abbr] = scores[k]
                row[label+"_vs_R138_"+abbr] = scores["d_"+k]
                row[label+"_vs_J039_"+abbr] = diff["d_"+k] if diff else "NA"
                row[label+"_vs_J024_"+abbr] = scores[k]-float(old[k])
            for k in ("other_d_precision","founder_d_precision","d_gene_p","d_gene_r",
                      "min_rate_recall","min_rate_precision"):
                row[label+"_"+k] = scores[k]
        if name in spec:
            low = min(row[w+"_vs_R138_"+a] for w in PANELS for a in ("p","r"))
            effect = min(row[w+"_vs_R138_f"] for w in PANELS)
            saved = ranks.pop((name,))
            reg.exact(saved,dict(mode=mode,eligible=str(take),min_pr=low,min_f1=effect))
            row.update(eligible=take,exclusions=saved["exclusions"])
            if take:
                ranking.append((-low,-effect,int(spec[name]["model"] is not None),int(spec[name]["veto"]),name))
        else:
            row.update(eligible=False,exclusions="reference")
        out.append(row)
    nominated = spec[min(ranking)[-1]] if ranking else None
    if (seal["chosen"]!=nominated or ranks or any(group for (_,t),group in data.items() if t!="decoded")):
        raise ValueError("Different ranking or remaining unexamined results")
    for r in out:
        r.update(selected=nominated is not None and r["policy"]==nominated["policy"],
                 pareto=prior.pareto(r,out))
    return out,nominated


def main():
    if task_cpus()!=1:
        raise ValueError("One CPU required")
    root = base()
    src,initial = sources(paths(root)),driver()
    dest = root/SELECTION
    dest.mkdir()
    clock,choice,summary,errors = {},{},[],[]
    with timed(clock,"controls"):
        controls = audit.controls(root)
    for mode in cases.MODES:
        with timed(clock,mode):
            rows,choice[mode] = examine(root,mode,controls)
            summary.extend(rows)
            errors.extend(estimate(root,mode))
    if len(summary)!=52 or len(errors)!=8 or src!=sources(paths(root)) or initial!=driver():
        raise ValueError("Incomplete or changed study")
    table(dest/"comparison.tsv",summary)
    table(dest/"prediction_error.tsv",errors)
    write(dest/"choice.json",choice)
    finish(dest,clock,src,initial,choice=choice)


if __name__=="__main__":
    main()
