"""J017. Select on the three registered whole-history D screens, before transfer."""
import argparse
from itertools import product
from math import isfinite
from statistics import mean

from common import timed,write
import joint_effects as effects
from joint_evidence import base,code,finish,sources,verify
import joint_gates as gates
import joint_panel as panel
from joint_scores import tab
from report import table
from witness_cases import DEV
from witness_extract import MODES,VIEWS

STAGES = ("J006","J010","J015")
WINDOWS = tuple(product(DEV,VIEWS))
METHODS = {"J006":("direct","context","observation"),
           "J010":("witness","contrast","tree"),
           "J015":("sparse","augmented")}
ADJUST = ("added_tp","added_fp","lost_tp","removed_fp")


def plan(stage,mode):
    recipes = {"R138":dict(method="none")}
    if stage=="J006":
        for method,c,j in product(METHODS[stage],(0,200,500,800,950),(0,900,980,995)):
            if c or j:
                recipes[f"{method}_c{c:03d}_m{j:03d}"] = dict(method=method,cut=c/1000,join=j/1000)
    else:
        methods = METHODS[stage]
        if stage=="J010" and mode=="seq":
            methods = methods[:2]
        scopes = ("base","linked") if stage=="J010" else ("linked",)
        for m,s,t,b in product(methods,scopes,(35,50,65,80,95),(0,15)):
            recipes[f"{m}_{s}_t{t:02d}_b{b:02d}"] = dict(method=m,scope=s,t=t/100,b=b/100)
    return recipes


def decision(stage,mode,method,summary,detail):
    if method=="none":
        return "control","none"
    if stage=="J010" and mode=="phy" and method!="tree":
        return "ablation","tree_features_required"
    if summary["decision"]!="check_strata":
        return "reject",summary["reasons"]
    reasons = []
    if summary["founder_d_precision"]<0:
        reasons.append("ancestral_precision")
    if summary["founder_d_f1"]<-.005:
        reasons.append("ancestral_f1")
    for s in detail:
        if s["stratum"]=="view":
            continue
        for k,x in (("precision",0.),("f1",-.005)):
            if s["d_"+k]<x:
                reasons.append(f"{s['stratum']}_{s['level']}_{k}")
    return ("reject",",".join(reasons)) if reasons else ("eligible","none")


def preference(r):
    return (-r["min_d_precision"],-r["d_f1"],STAGES.index(r["stage"]),
            METHODS[r["stage"]].index(r["method"]),r.get("scope",""),r["policy"])


def select(rows,mode):
    candidates = [x for x in rows if x["mode"]==mode and x["state"]=="eligible"]
    if not candidates:
        return dict(mode=mode,stage=None,policy="R138")
    r = min(candidates,key=preference)
    return dict(mode=mode,stage=r["stage"],policy=r["policy"],**plan(r["stage"],mode)[r["policy"]])


def exact(values,reference):
    for k,x in reference.items():
        if isinstance(x,str):
            ok = values[k]==x
        else:
            ok = isfinite(float(values[k])) and float(values[k])==x
        if not ok:
            raise ValueError(f"Changed endpoint {k}: {values[k]} != {x}")


def unique(rows,fields):
    result = {}
    for r in rows:
        idx = tuple(r[k] for k in fields)
        if idx in result:
            raise ValueError(f"Duplicate entry {idx}")
        result[idx] = r
    return result


def controls(root):
    all_runs = [root.parent/f"J002-{k}" for k in DEV]
    if verify(root)["source"]!=sources(all_runs):
        raise ValueError("Not the complete developmental control")
    rows = unique(tab(root/"availability.tsv"),("key","view","mode","arm"))
    if (set(rows)!=set(product(DEV,VIEWS,MODES,("R138","control")))
            or any(r["status"]!="complete" for r in rows.values())):
        raise ValueError("Incomplete availability")
    baseline = unique(tab(root/"metrics.tsv"),("key","view","mode","arm","scope"))
    if set(baseline)!=set(product(DEV,VIEWS,MODES,("R138","control"),("observed","shared"))):
        raise ValueError("Incomplete control")
    return baseline


def decode(row,baseline,mode):
    spec = panel.design(row["key"])
    exact(row,dict(mode=mode,scale=spec["rate"],taxa=spec["taxa"],clustered=str(spec["clustered"])))
    values = {k:row[k] for k in ("key","view","mode","scale","taxa","clustered")}
    for name in (*ADJUST,"tp","fp","fn"):
        values[name] = int(row[name])
        if values[name]<0:
            raise ValueError("Negative count")
    for prefix in ("","shared_","founder_","other_"):
        prior = baseline[row["key"],row["view"],mode,"R138","shared" if prefix=="shared_" else "observed"]
        ctrl = "" if prefix=="shared_" else prefix
        before = effects.metrics(*(int(prior[ctrl+k]) for k in ("tp","fp","fn")))
        after = effects.metrics(*(int(row[prefix+k]) for k in ("tp","fp","fn")))
        if before["tp"]+before["fn"]!=after["tp"]+after["fn"]:
            raise ValueError("Changed reference universe")
        if not prefix and (before["tp"]+values["added_tp"]-values["lost_tp"]!=after["tp"] or
                before["fp"]+values["added_fp"]-values["removed_fp"]!=after["fp"]):
            raise ValueError("Incorrect edit accounting")
        for k in gates.RATIOS:
            values[prefix+"d_"+k] = after[k]-before[k]
            if not prefix:
                values[k] = after[k]
            exact(row,{prefix+k:after[k],prefix+"d_"+k:after[k]-before[k]})
        if row["policy"]=="R138" and (after!=before or any(values[k] for k in ADJUST)):
            raise ValueError("Control does not reproduce")
    return values


def audit(folder,stage,mode,baseline):
    seal = verify(folder)
    plan_rows = plan(stage,mode)
    results = unique(tab(folder/"screen.tsv"),("policy",))
    hist = unique(tab(folder/"histories.tsv"),("policy","key","view"))
    interval = unique(tab(folder/"intervals.tsv"),("policy","metric"))
    detail = unique(tab(folder/"strata.tsv"),("policy","stratum","level"))
    if (seal["mode"]!=mode or set(results)!={(p,) for p in plan_rows}
            or set(hist)!=set(product(plan_rows,DEV,VIEWS))
            or set(interval)!=set(product(plan_rows,gates.DELTAS))
            or len(detail)!=10*len(plan_rows)):
        raise ValueError("Incomplete method evaluation")
    raw,records,paired,bystratum = [],[],[],[]
    for p,fields in plan_rows.items():
        original = results[p,]
        exact(original,dict(**fields,mode=mode))
        observed = [hist[p,k,v] for k,v in WINDOWS]
        rows = [decode(r,baseline,mode) for r in observed]
        summary,strata,ci = gates.screen(rows,DEV)
        state,reasons = decision(stage,mode,fields["method"],summary,strata)
        if state not in ("ablation","control"):
            exact(original,summary)
            if summary["decision"]=="check_strata":
                raw.append(p)
        else:
            exact(original,{k:v for k,v in summary.items() if k not in ("reasons","decision")})
            exact(original,dict(decision=state))
        tag = dict(stage=stage,mode=mode,policy=p)
        for r in strata:
            exact(detail[p,r["stratum"],r["level"]],r)
            bystratum.append(dict(**tag,**r))
        for r in ci:
            exact(interval[p,r["metric"]],r)
            paired.append(dict(**tag,**r))
        if stage!="J006":
            for name in ("gene_p","gene_r","gene_f1","d_gene_p","d_gene_r","d_gene_f1"):
                summary[name] = mean(float(r[name]) for r in observed)
            for name in ("indirect_added_tp","indirect_added_fp","indirect_lost_tp","indirect_removed_fp"):
                summary[name] = sum(int(r[name]) for r in observed)
                exact(original,{name:summary[name]})
        records.append(dict(**tag,**fields,**summary,state=state,exclusions=reasons))
    if sorted(seal["screened"])!=sorted(raw):
        raise ValueError("Missing source-screen decision")
    return records,paired,bystratum


def run(dest,control="J003-main"):
    root = base()
    origin = root/control
    inputs = [origin]+[root/f"{stage}-{mode}" for stage,mode in product(STAGES,MODES)]
    source = sources(inputs)
    driver = code(__file__,gates,effects,panel)
    dest.mkdir()
    clock = {}
    baseline = controls(origin)
    records,intervals,strata = [],[],[]
    decisions = {}
    for mode in MODES:
        for stage in STAGES:
            with timed(clock,stage+"-"+mode):
                a,b,c = audit(root/f"{stage}-{mode}",stage,mode,baseline)
            records.extend(a)
            intervals.extend(b)
            strata.extend(c)
        decisions[mode] = select(records,mode)
        print(decisions[mode],flush=True)
    def proposed(r):
        win = decisions[r["mode"]]
        return (r["stage"],r["policy"])==(win["stage"],win["policy"])
    table(dest/"all.tsv",records)
    for name,rows in (("selected",records),("intervals",intervals),("strata",strata)):
        short = [r for r in rows if proposed(r)]
        if short:
            table(dest/f"{name}.tsv",short)
    write(dest/"choice.json",decisions)
    if sources(inputs)!=source or driver!=code(__file__,gates,effects,panel):
        raise ValueError("Changed development data")
    finish(dest,clock,source,driver,choice=decisions)


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("output")
    p.add_argument("--control",default="J003-main")
    args = p.parse_args()
    run(base()/args.output,args.control)
