"""J024. Re-derive eligibility and ordering from frozen controls, not a headline F1."""
import argparse
from math import isfinite
from statistics import mean

import mixed_review as review
from mixed_review import cases,risk,registration as reg
from common import timed,write
from joint_evidence import base,code,finish,sources,verify
import joint_gates as gates
from joint_scores import tab
from report import table


WINDOWS = tuple((k,v) for k in cases.KEYS for v in cases.views(k))
GENES = ("gene_p","gene_r","gene_f1")
OUTCOMES = ("tp","fp","fn")


def driver():
    return {**review.driver(),**code(__file__,reg.panel)}


def paths(root):
    return [root/"J003-main"]+[root/f"J016-{k}" for k in cases.U]+[root/f"J024-{m}" for m in cases.MODES]


def controls(root):
    lookup = reg.controls(root/"J003-main")
    for key in cases.U:
        folder = root/f"J016-{key}"
        seal = verify(folder)
        rows = reg.unique(tab(folder/"runs.tsv"),("mode",))
        if (seal["spec"]!=cases.shift.study.trials.sh.design(key) or set(rows)!={(m,) for m in cases.MODES}
                or seal["driver"]!=cases.shift.study.trials.driver()):
            raise ValueError("Changed U control")
        for (mode,),row in rows.items():
            reg.exact(row,dict(key=key,view="stress",arm="R138",status="complete"))
            for scope in ("shared","observed"):
                lookup[key,"stress",mode,"R138",scope] = row
    return lookup


def decode(r,mode,prior,original):
    key,view = r["key"],r["view"]
    info = reg.panel.design(key) if key in cases.D else cases.shift.study.trials.sh.design(key)
    reg.exact(r,dict(mode=mode,scale=info["rate"],taxa=info["taxa"],clustered=str(info["clustered"])))
    out = dict(key=key,mode=mode,view=view,taxa=info["taxa"],scale=info["rate"],clustered=info["clustered"])
    for k in (*reg.ADJUST,"edits"):
        out[k] = int(r[k])
        if out[k]<0:
            raise ValueError("Negative edit count")
    for prefix in ("","shared_","founder_","other_"):
        tag = "shared" if prefix=="shared_" else "observed"
        ref = prior[key,view,mode,"R138",tag]
        old = reg.effects.metrics(*(int(ref[("" if tag=="shared" else prefix)+k]) for k in OUTCOMES))
        new = reg.effects.metrics(*(int(r[prefix+k]) for k in OUTCOMES))
        if old["tp"]+old["fn"]!=new["tp"]+new["fn"]:
            raise ValueError("Reference coverage changed")
        if not prefix:
            if (new["tp"]!=old["tp"]+out["added_tp"]-out["lost_tp"]
                    or new["fp"]!=old["fp"]+out["added_fp"]-out["removed_fp"]):
                raise ValueError("Changes do not add up")
            out.update(new)
        if r["policy"]=="R138" and (new!=old or any(out[k] for k in reg.ADJUST)):
            raise ValueError("Unexpected control changes")
        for k in gates.RATIOS:
            out[prefix+"d_"+k] = new[k]-old[k]
            reg.exact(r,{prefix+k:new[k],prefix+"d_"+k:new[k]-old[k]})
    if any(int(r["founder_"+k])+int(r["other_"+k])!=out[k] for k in OUTCOMES):
        raise ValueError("Strata do not sum")
    for k in GENES:
        a,b = float(r[k]),float(original[k])
        if not (0<=a<=1 and 0<=b<=1):
            raise ValueError("Invalid gene endpoint")
        reg.exact(r,{"d_"+k:a-b})
        out[k],out["d_"+k] = a,a-b
    return out


def independent(rows,d):
    def minimum(key,metric):
        return min(mean(r[metric] for r in rows if r[key]==v) for v in {r[key] for r in rows})
    def avg(k):
        return mean(r[k] for r in rows)
    field = "view" if d else "scale"
    weak = minimum(field,"d_precision")
    worst = minimum(field,"d_f1")
    lower = minimum("scale","d_recall")
    change = avg("d_f1")
    gain = sum(r["added_tp"]+r["removed_fp"]-r["lost_tp"]-r["added_fp"] for r in rows)
    before = gain+sum(r["fp"]+r["fn"] for r in rows)
    if before<=0:
        raise ValueError("No errors in control")
    ok = (avg("d_precision")>0 and avg("d_recall")>0 and min(weak,worst)>=0
       and avg("founder_d_precision")>=0 and avg("d_gene_p")>=0 and lower>=-.002)
    if d:
        ok = ok and (change>=.002 or (change>0 and gain/before>=.1)) and avg("founder_d_f1")>=-.005
        for by in ("scale","taxa","clustered"):
            ok = ok and minimum(by,"d_precision")>=0 and minimum(by,"d_f1")>=-.005
    values = {k:avg(k) for k in (*gates.RATIOS,*gates.DELTAS,*GENES,*["d_"+k for k in GENES])}
    values.update(min_d_precision=weak,min_d_f1=worst,min_rate_recall=lower,error_reduction=gain/before)
    if any(not isfinite(k) for k in values.values()):
        raise ValueError("Nonfinite summary")
    return dict(**values,eligible=str(ok))


def audit(root,mode,prior):
    folder = root/f"J024-{mode}"
    meta = verify(folder)
    if (meta["driver"]!=review.driver() or meta["source"]!=sources(review.inputs(root,mode))
            or meta["mode"]!=mode):
        raise ValueError("Unregistered method comparison")
    panels = reg.unique(tab(folder/"panel.tsv"),("policy","panel"))
    ci = reg.unique(tab(folder/"intervals.tsv"),("policy","panel","metric"))
    trials = reg.unique(tab(folder/"histories.tsv"),("policy","key","view"))
    ranks = reg.unique(tab(folder/"ranks.tsv"),("policy",))
    if (len(trials)!=40*len(WINDOWS) or len(panels)!=80 or len(ranks)!=39
            or len(ci)!=80*len(gates.DELTAS)):
        raise ValueError("Policy coverage")
    methods = risk.policies(mode)
    best = []
    for name in ("R138",*methods):
        records = [decode(trials[name,k,v],mode,prior,trials["R138",k,v]) for k,v in WINDOWS]
        ok = name!="R138" and "_original_" not in name
        by = []
        for group,keys in zip(("D","U"),(cases.D,cases.U)):
            items = [r for r in records if r["key"] in keys]
            summary = independent(items,group=="D")
            reg.exact(panels[name,group],summary)
            for r in gates.paired(items,keys,cases.views(keys[0])):
                reg.exact(ci[name,group,r["metric"]],r)
            ok &= summary["eligible"]=="True"
            by.append(summary)
        if name!="R138":
            p = min(r["min_d_precision"] for r in by)
            f = min(r["d_f1"] for r in by)
            method = methods[name]["method"]
            reg.exact(ranks[name,],dict(method=method,mode=mode,worst_p=p,worst_f1=f,eligible=str(ok)))
            if ok:
                best.append((-p,-f,("mixed","profile","agreement").index(method),name))
    winner = methods[min(best)[-1]] if best else None
    if winner!=meta["chosen"]:
        raise ValueError("Independent winner disagrees")
    selected = {"R138"} if winner is None else {"R138",winner["policy"]}
    summary = {name:[r for r in tab(folder/f"{name}.tsv") if r["policy"] in selected]
               for name in ("panel","intervals","strata","histories")}
    return winner,summary,list(ranks.values())


def run(dest):
    root = base()
    data = paths(root)
    initial,source = driver(),sources(data)
    result,choice,clock = {},{},{}
    dest.mkdir()
    prior = controls(root)
    for m in cases.MODES:
        with timed(clock,m):
            choice[m],bundle,ranks = audit(root,m,prior)
            for name,items in dict(**bundle,ranks=ranks).items():
                result.setdefault(name,[]).extend(items)
    for name,items in result.items():
        table(dest/f"{name}.tsv",items)
    write(dest/"choice.json",choice)
    if sources(data)!=source or driver()!=initial:
        raise ValueError("Inputs changed")
    finish(dest,clock,source,initial,choice=choice)


if __name__=="__main__":
    args = argparse.ArgumentParser(description=__doc__)
    args.add_argument("output")
    run(base()/args.parse_args().output)
