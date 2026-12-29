"""D-only post-selection diagnosis, from out-of-fold predictions, never refitted labels."""
import argparse
from collections import defaultdict
from itertools import product

import numpy as np

from common import read,timed
from joint_evidence import base,code,finish,sources,verify
from joint_effects import member
from joint_scores import tab
from report import table

import ancestry_opt as opt
import ancestry_cases as old
import development_selection as registry
import remote_cases as data
import remote_fit as fit
import remote_predict as predict
import remote_readback as score


CATEGORIES = ("added_tp","added_fp","lost_tp","removed_fp","retained_tp","retained_fp","missed")
COUNTS = CATEGORIES+tuple("indirect_"+k for k in CATEGORIES[:4])


def outcomes(prior,after,truth,signed):
    bits = prior.astype(np.int8)*4+after.astype(np.int8)*2+truth.astype(np.int8)
    masks = {label:bits==v for label,v in zip(CATEGORIES,(3,2,5,4,7,6,1))}
    for label in CATEGORIES[:4]:
        unfavorable = signed<=0 if label.startswith("added") else signed>=0
        masks["indirect_"+label] = masks[label]&unfavorable
    return masks


def classes(obs,p,events,choice):
    d = obs.design
    truth = member(d.code(),obs.truth)
    after = np.where(events==-2,d.called,events>=0)
    signed = opt.affinity(p,d.called,choice["t"],choice["b"])
    masks = outcomes(d.called,after,truth,signed)
    x,y = d.tasks
    locations = np.array([obs.case.origins[g][0] for g in obs.names])
    same = locations[x]==locations[y]
    locus = np.array([obs.case.kinds[g] for g in obs.names])
    if (~same&truth).any() or (truth&~obs.founder).any():
        raise ValueError("Invalid lineage label")
    error = np.select([truth,~same,~obs.founder],["ortholog","unrelated","ancestral"],default="recent")
    groups = dict(locus=np.where(same,locus[x],"unrelated"),decoy=error,event=old.strata(d),
                  opportunity=np.where(d.domain("base"),"prior","remote"),
                  view=np.full(len(x),d.view))
    if d.mode=="seq":
        # Is the *founder* decision adverse? A post-root paralog may be correctly grouped.
        groups["target"] = np.where(obs.founder,"same_founder","different_founders")
    return groups,masks


def counts(masks,keep):
    return {k:int(np.count_nonzero(mask&keep)) for k,mask in masks.items()}


def one(obs,p,events,choice,expected):
    groups,masks = classes(obs,p,events,choice)
    whole = counts(masks,True)
    registry.exact(expected,{k:whole[k] for k in COUNTS if k in expected})
    outside = dict(missed=obs.status["fn"]-whole["added_tp"]-whole["missed"],
                   retained_tp=obs.status["tp"]-whole["lost_tp"]-whole["retained_tp"],
                   retained_fp=obs.status["fp"]-whole["removed_fp"]-whole["retained_fp"])
    if min(outside.values())<0:
        raise ValueError("Negative residual")
    registry.exact(expected,dict(fn=obs.status["fn"]+whole["lost_tp"]-whole["added_tp"],
        fp=obs.status["fp"]+whole["added_fp"]-whole["removed_fp"],
        tp=obs.status["tp"]+whole["added_tp"]-whole["lost_tp"]))
    stamp = dict(key=obs.design.key,view=obs.design.view,scale=obs.rates["rate"],mode=obs.design.mode)
    for field,labels in groups.items():
        for label in np.unique(labels):
            totals = counts(masks,labels==label)
            if sum(totals.values()):
                yield dict(**stamp,by=field,level=label,**totals)
        if sum(outside.values()):
            yield dict(**stamp,by=field,level="outside",**{k:outside.get(k,0) for k in COUNTS})


def aggregate(rows):
    summary = defaultdict(lambda:dict.fromkeys(COUNTS,0))
    for r in rows:
        total = summary[r["mode"],r["scale"],r["by"],r["level"]]
        for k in COUNTS:
            total[k]+=r[k]
    return [dict(mode=m,scale=s,by=f,level=v,**totals)
            for (m,s,f,v),totals in sorted(summary.items())]


def run(dest):
    root = base()
    chosen = root/"J017-selection"
    choices = verify(chosen)["choice"]
    if any(c["stage"]!="J015" for c in choices.values()):
        raise ValueError("These diagnostics require wider D proposals")
    dest.mkdir()
    clock,details,inputs = {},[],[chosen]
    driver = code(__file__,registry,old,opt,data,fit,predict,score)
    for mode in registry.MODES:
        src = root/f"J015-proposals-{mode}"
        judge = root/f"J015-{mode}"
        files,held = fit.predictions(root,mode)
        for path in (src,judge):
            if verify(path)["source"]!=sources(files):
                raise ValueError("Different held predictions")
            files.append(path)
        inputs.extend(p for p in files if p not in inputs)
        policy = choices[mode]["policy"]
        exp = registry.unique((r for r in tab(judge/"histories.tsv") if r["policy"]==policy),
                              ("key","view"))
        if set(exp)!=set(registry.WINDOWS):
            raise ValueError("Missing history")
        for key in registry.DEV:
            with timed(clock,mode+"-"+key):
                for obs in data.cases(root,key,mode):
                    view = obs.design.view
                    p = fit.scores(held,key,view,mode)[choices[mode]["method"]]
                    with np.load(src/f"{key}-{view}.npz",allow_pickle=False) as saved:
                        idx, = np.flatnonzero(saved["names"]==policy)
                        events = saved["events"][idx]
                    details.extend(one(obs,p,events,choices[mode],exp[key,view]))
    summary = aggregate(details)
    for mode,scale in product(registry.MODES,(.45,.87)):
        by = defaultdict(list)
        for item in summary:
            if (item["mode"],item["scale"])==(mode,scale):
                by[item["by"]].append(item)
        if len({tuple(sum(r[k] for r in rows) for k in COUNTS) for rows in by.values()})!=1:
            raise ValueError("Nonadditive event counts")
    table(dest/"changes.tsv",summary)
    table(dest/"histories.tsv",details)
    finish(dest,clock,sources(inputs),driver,choice=choices)


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("output")
    args = p.parse_args()
    run(base()/args.output)
