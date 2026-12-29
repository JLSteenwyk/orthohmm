"""J039. Independent eligibility, trade-offs and calibration checks for all variants."""
import argparse
from collections import defaultdict
from statistics import mean

import numpy as np

from common import task_cpus,timed,write
from joint_evidence import base,code,finish,sources,verify
from joint_scores import tab
from report import table
import relationship_review as review
from relationship_review import project,gates,reg,CONTROL,cases


audit = review.frozen.audit
PANELS = {"D":cases.D,"U":cases.U}


def paths(root):
    return audit.paths(root)+[root/f"J039-{m}" for m in cases.MODES]


def driver():
    return {**review.driver(),**code(__file__)}


def compare(a,b,row):
    record = {k:a[k] for k in ("mode","key","view","scale","clustered","taxa")}
    for k in ("tp","fp","fn"):
        record[k] = int(a[k])
    for prefix in ("","shared_","founder_","other_"):
        def endpoint(r):
            return reg.effects.metrics(*(int(r[prefix+k]) for k in audit.OUTCOMES))
        cur,prior = endpoint(a),endpoint(b)
        for k in gates.RATIOS:
            record[prefix+k] = cur[k]
            record[prefix+"d_"+k] = cur[k]-prior[k]
    for k in audit.GENES:
        record[k] = float(a[k])
        record["d_"+k] = record[k]-float(b[k])
    reg.exact(row,record)
    edits = {k:int(row[k]) for k in reg.ADJUST}
    if (min(edits.values())<0 or edits["added_tp"]-edits["lost_tp"]!=int(a["tp"])-int(b["tp"])
            or edits["added_fp"]-edits["removed_fp"]!=int(a["fp"])-int(b["fp"])):
        raise ValueError("Differential edit totals")
    record.update(edits)
    return record


def additional(rows):
    def avg(k):
        return mean(v[k] for v in rows)
    values = {k:avg(k) for k in (*gates.RATIOS,*gates.DELTAS,*audit.GENES,*["d_"+k for k in audit.GENES])}
    rates = {r["scale"] for r in rows}
    for k in ("precision","recall"):
        values["min_rate_"+k] = min(mean(v["d_"+k] for v in rows if v["scale"]==a) for a in rates)
    now = sum(v["fn"]+v["fp"] for v in rows)
    before = sum(v["fn"]+v["fp"]+v["added_tp"]-v["lost_tp"]-v["added_fp"]+v["removed_fp"]
                 for v in rows)
    if len(rates)!=2 or before<=0 or now<0:
        raise ValueError("Invalid rates or error budget")
    values["error_reduction"] = (before-now)/before
    ok = (min(values["d_"+k] for k in gates.RATIOS)>0 and values["d_gene_p"]>=0
          and (values["d_f1"]>=.001 or values["error_reduction"]>=.05)
          and min(values["min_rate_precision"],values["min_rate_recall"])>=-.002)
    return dict(**values,eligible=str(ok))


def pareto(row,others):
    # Nondominated over precision and recall in *both* panels simultaneously.
    axes = ("D_p","D_r","U_p","U_r")
    return not any(all(r[k]>=row[k] for k in axes) and any(r[k]>row[k] for k in axes)
                   for r in others)


def check_deltas(rows,path,name,which,label,fn):
    summary = fn(rows)
    reg.exact(path[which,"panel"][name,label],summary)
    keys = PANELS[label]
    for ci in gates.paired(rows,keys,cases.views(keys[0])):
        reg.exact(path[which,"intervals"][name,label,ci["metric"]],ci)
    return summary


def load(folder,methods):
    result = {}
    for who,names in (("R138",methods+("R138",CONTROL)),("J024",methods)):
        for name,keys,count in (("panel",("panel",),2),("intervals",("panel","metric"),2*len(gates.DELTAS)),
                                ("histories",("key","view"),len(audit.WINDOWS))):
            data = reg.unique(tab(folder/f"{who}_{name}.tsv"),("policy",*keys))
            if len(data)!=count*len(names) or {k[0] for k in data}!=set(names):
                raise ValueError("Incomplete relationship records")
            result[who,name] = data
    return result


def examine(root,mode,original):
    folder = root/f"J039-{mode}"
    m = verify(folder)
    if (m["mode"]!=mode or m["driver"]!=review.driver()
            or m["source"]!=sources(review.paths(root,mode))):
        raise ValueError("Changed relationship review")
    plans = project.policies(mode)
    data = load(folder,tuple(plans))
    raw,changed = data["R138","histories"],data["J024","histories"]
    ranking = reg.unique(tab(folder/"ranks.tsv"),("policy",))
    if len(ranking)!=len(plans):
        raise ValueError("Rank coverage")
    profile,best = [],[]
    for name in ("R138",CONTROL,*plans):
        a = [audit.decode(raw[name,k,v],mode,original,raw["R138",k,v]) for k,v in audit.WINDOWS]
        b = [compare(raw[name,k,v],raw[CONTROL,k,v],changed[name,k,v])
             for k,v in audit.WINDOWS] if name in plans else []
        row = dict(mode=mode,policy=name)
        eligible = bool(b)
        for label,keys in PANELS.items():
            reduced = [x for x in a if x["key"] in keys]
            new = check_deltas(reduced,data,name,"R138",label,lambda items:audit.independent(items,label=="D"))
            eligible &= new["eligible"]=="True"
            rel = (check_deltas([x for x in b if x["key"] in keys],data,name,"J024",label,additional)
                   if b else None)
            if rel:
                eligible &= rel["eligible"]=="True"
            for key,s in zip(gates.RATIOS,("p","r","f")):
                row[label+"_"+s] = new[key]
                row[label+"_vs_R138_"+s] = new["d_"+key]
                row[label+"_vs_J024_"+s] = rel["d_"+key] if rel else "NA"
            row[label+"_gene_p"] = new["gene_p"]
            row[label+"_vs_J024_errors"] = rel["error_reduction"] if rel else "NA"
        if b:
            low = min(row[x+"_vs_J024_"+k] for x in PANELS for k in ("p","r"))
            weak = min(row[x+"_vs_J024_f"] for x in PANELS)
            terms,move = plans[name]["terms"],plans[name]["move"]
            saved = ranking[name,]
            reg.exact(saved,dict(mode=mode,eligible=str(eligible),min_pr=low,min_f1=weak,terms=terms,move=str(move)))
            if eligible:
                best.append((-low,-weak,terms,move,name))
            row["reason"] = saved["reasons"]
        else:
            row["reason"] = "control"
        row["eligible"] = eligible
        profile.append(row)
    chosen = plans[min(best)[-1]] if best else None
    if chosen!=m["chosen"]:
        raise ValueError("Different independently derived choice")
    for row in profile:
        row["frontier"] = pareto(row,profile)
    return chosen,profile


def calibration(folder,mode):
    rows = reg.unique(tab(folder/"calibration.tsv"),("key","view","method","prior"))
    methods = ("profile",*project.METHODS)
    if any(r["mode"]!=mode for r in rows.values()) or len(rows)!=len(methods)*len(audit.WINDOWS)*2:
        raise ValueError("Incomplete score diagnostics")
    values = defaultdict(list)
    for key,v in audit.WINDOWS:
        for flag,keep in (("all",("0","1")),("called",("1",)),("uncalled",("0",))):
            n = pos = None
            for method in methods:
                def total(k):
                    return sum(float(rows[key,v,method,p][k]) for p in keep)
                size,count = total("n"),total("positives")
                if not size or (n and (n,pos)!=(size,count)):
                    raise ValueError("Calibration denominators changed")
                n,pos = size,count
                values[key,flag,method].append((total("squared_error")/size,(total("expected")-count)/size))
    for label,keys in PANELS.items():
        for flag in ("all","called","uncalled"):
            prev = None
            for method in methods:
                z = np.asarray([np.mean(values[k,flag,method],axis=0) for k in keys])
                if prev is None:
                    prev = z[:,0]
                delta = z[:,0]-prev
                lo,hi = np.quantile(gates.weights(len(keys))@delta,[.025,.975])
                yield dict(mode=mode,panel=label,stratum=flag,method=method,
                           brier=mean(z[:,0]),bias=mean(z[:,1]),d_brier=mean(delta),
                           low=lo,high=hi,improved=int((delta<0).sum()))


def run(dest):
    if task_cpus()!=1:
        raise ValueError("One CPU for audit")
    root = base()
    initial,src = driver(),sources(paths(root))
    dest.mkdir()
    clock,rows,choices,cal = {},[],{},[]
    original = audit.controls(root)
    for mode in cases.MODES:
        with timed(clock,mode):
            chosen,profile = examine(root,mode,original)
            rows.extend(profile)
            choices[mode] = chosen
            cal.extend(calibration(root/f"J039-{mode}",mode))
    if sources(paths(root))!=src or driver()!=initial:
        raise ValueError("Audit inputs changed")
    table(dest/"comparisons.tsv",rows)
    table(dest/"calibration.tsv",cal)
    write(dest/"choice.json",choices)
    finish(dest,clock,src,initial,choice=choices)


if __name__=="__main__":
    args = argparse.ArgumentParser(description=__doc__)
    args.add_argument("output")
    run(base()/args.parse_args().output)
