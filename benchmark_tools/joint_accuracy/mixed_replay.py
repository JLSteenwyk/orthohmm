"""Replay selected assignments with deployment code and diagnose losses, never rescreen."""
import argparse
import numpy as np

import mixed_lock as lock
import mixed_apply as app
import candidate_changes as changes
from mixed_lock import cases,calibration as mix
from joint_evidence import base,code,finish,sources,verify
from common import timed
from joint_scores import tab
from report import table
import transfer_scores as assess


def driver():
    return {**app.driver(),**lock.driver(),**code(__file__,changes,assess)}


def evidence(root,mode):
    return lock.paths(root)+[root/f"J022-{mode}-{i}" for i in range(4)]+[
            root/f"J023-{mode}",root/f"J024-{mode}"]


def deployment(folder,selected):
    models = {}
    schema = lock.structure(selected)
    for k in schema["widths"]:
        with np.load(folder/f"{k}.npz",allow_pickle=False) as f:
            models[k] = dict(f)
    return selected,models,schema["fields"]


def same(d,data,expected,p):
    groups,events = expected
    labels = dict(group=groups,events=events,probability=p)
    for k,v in labels.items():
        if not np.array_equal(data[k],v):
            raise ValueError(f"Mixed deployment replay failed: {k}")
    new = np.where(events==-2,d.called,events>=0)
    codes = d.code()
    for name,mask in (("added",new&~d.called),("dropped",d.called&~new)):
        if not np.array_equal(data[name],np.sort(codes[mask])):
            raise ValueError("Replayed changes disagree")


def run(dest,mode):
    root = base()
    inputs = evidence(root,mode)
    source,initial = sources(inputs),driver()
    record = lock.choice(root,mode)
    selected = record["policy"]
    held = mix.folds(root,mode)
    verify(inputs[-1])
    lock.audit.review.project.check(inputs[-2],root,mode)
    expected = changes.registry.unique((r for r in tab(inputs[-1]/"histories.tsv")
                         if r["policy"]==selected),("key","view"))
    clock,detail,ledger = {},[],[]
    dest.mkdir()
    for key in cases.KEYS:
        with timed(clock,key):
            settings = deployment(held[key],record)
            for obs in cases.observed(root,key,mode):
                d = obs.design
                data,stats = app.evaluate(d,settings)
                name = f"{key}-{d.view}.npz"
                with np.load(inputs[-2]/name,allow_pickle=False) as arrays:
                    i, = np.flatnonzero(arrays["names"]==selected)
                    original = arrays["groups"][i],arrays["events"][i]
                p = app.risk.evidence(mix.scores(root,held,d),d.called,record["method"])
                same(d,data,original,p)
                reference = expected.pop((key,d.view))
                actual = assess.compare(obs,data)
                changes.registry.exact(reference,{k:v for k,v in actual.items() if k in reference})
                detail.extend(changes.one(obs,p,original[1],record,reference))
                ledger.append(dict(key=key,view=d.view,mode=mode,policy=selected,
                    interactions=len(p),added=len(data["added"]),dropped=len(data["dropped"]),**stats))
    if expected or len(ledger)!=len(lock.audit.WINDOWS) or sources(inputs)!=source or initial!=driver():
        raise ValueError("Coverage or source drift")
    table(dest/"replay.tsv",ledger)
    table(dest/"changes.tsv",changes.aggregate(detail))
    table(dest/"histories.tsv",detail)
    finish(dest,clock,source,initial,choice=record)


if __name__=="__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("output")
    ap.add_argument("mode",choices=cases.MODES)
    cfg = ap.parse_args()
    run(base()/cfg.output,cfg.mode)
