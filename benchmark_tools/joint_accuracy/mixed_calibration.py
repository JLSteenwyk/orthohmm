"""Post-training attribution only; never use these diagnostics as a selection rule."""
import argparse
from itertools import product
from statistics import mean

import numpy as np

import mixed_fit as mix
from mixed_fit import cases
from common import timed
from joint_evidence import base,code,finish,sources,verify
from joint_scores import tab
from report import table
import remote_fit as original


def contrast(target,forecasts,mask):
    y = target[mask].astype(float)
    if not len(y) or not np.isfinite(y).all():
        raise ValueError("Invalid comparison panel")
    values = dict(n=len(y),positive=int(y.sum()),fraction=float(y.mean()))
    for name,p in forecasts.items():
        if target.shape!=p.shape or not np.isfinite(p).all() or np.any((p<0)|(p>1)):
            raise ValueError("Invalid forecasts")
        x = p[mask]
        values["brier_"+name] = float(np.mean(np.square(x-y)))
        values["bias_"+name] = float(np.mean(x-y))
    for method,before in (("mixed","original"),("profile","mixed")):
        k = "d_brier_"+method
        values[k] = values["brier_"+method]-values["brier_"+before]
    return values


def summarize(history,keys):
    observations = [(r["key"],r["view"]) for r in history]
    expected = {(k,v) for k in keys for v in cases.views(k)}
    if set(observations)!=expected or len(expected)!=len(observations):
        raise ValueError("Missing held data")
    label = ("panel","mode","prior")
    summary = {k:history[0][k] for k in label}
    if any(any(r[k]!=v for k,v in summary.items()) for r in history):
        raise ValueError("Incompatible strata")
    metrics = [k for k in history[0] if k.startswith(("brier","bias","d_brier","fraction"))]
    summary.update(histories=len(keys),n=sum(r["n"] for r in history),
                   positive=sum(r["positive"] for r in history))
    for k in metrics:
        per = np.array([mean(r[k] for r in history if r["key"]==key) for key in keys])
        summary[k] = mean(per)
        if k.startswith("d_brier"):
            values = mix.cases.shift.study.gates.weights(len(keys))@per
            summary[k+"_lower"],summary[k+"_upper"] = np.quantile(values,[.025,.975])
            summary[k+"_better"] = int((per<0).sum())
    return summary


def forecasts(root,m,held,prior,d):
    pred = mix.scores(root,held,d)
    if d.key in cases.D:
        old = original.scores(prior,d.key,d.view,m)["augmented"]
    else:
        with np.load(root/f"J017-predict-{m}-{d.key}/stress.npz",allow_pickle=False) as data:
            if not np.array_equal(d.called,data["called"]) or any(not np.array_equal(a,data[k])
                    for k,a in zip(("x","y"),d.tasks)):
                raise ValueError("Different archived predictions")
            old = data["probability"]
    return dict(original=old,**pred)


def assess(root,mode,clock):
    _,prior = original.predictions(root,mode)
    held = mix.folds(root,mode)
    rows = []
    for key in cases.KEYS:
        with timed(clock,mode+"-"+key):
            for v in cases.views(key):
                d = cases.design(root,key,v,mode)
                p = forecasts(root,mode,held,prior,d)
                y = mix.example(root,key,v,mode).y
                for label,mask in (("called",d.called),("uncalled",~d.called),
                                   ("all",np.ones(len(y),bool))):
                    rows.append(dict(mode=mode,panel=key[0],key=key,view=v,
                                     prior=label,**contrast(y,p,mask)))
    return rows


def driver():
    return {**mix.driver(),**code(__file__,original,cases.shift.study.gates)}


def run(dest):
    root = base()
    files = mix.source_files(root)
    files+= [root/f"J017-predict-{m}-{k}" for m,k in product(cases.MODES,cases.U)]
    files+= [root/f"{p}-{m}-{i}" for p,m,i in product(("J014","J022"),cases.MODES,range(4))]
    initial,src = driver(),sources(files)
    dest.mkdir()
    clock,results,summary = {},[],[]
    mix.audit(root)
    for m in cases.MODES:
        data = assess(root,m,clock)
        results.extend(data)
        for keys,label in product((cases.D,cases.U),("called","uncalled","all")):
            summary.append(summarize([r for r in data if r["prior"]==label and r["key"] in keys],keys))
    if initial!=driver() or sources(files)!=src:
        raise ValueError("Input drift")
    table(dest/"held.tsv",results)
    table(dest/"summary.tsv",summary)
    finish(dest,clock,src,initial)


if __name__=="__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("output")
    run(base()/ap.parse_args().output)
