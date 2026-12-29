"""J035 held-development diagnostics. No held-transfer or empirical inputs."""
import argparse
from collections import defaultdict

import numpy as np

import residual_logic as logic
import mixed_replay as replay
from common import timed
from joint_evidence import base,code,finish,sources,verify
from joint_scores import tab
from report import table


def driver():
    return {**replay.driver(),**code(__file__,logic,logic.ancestry,logic.assignment,logic.opt)}


def aggregate(rows,fields,counts):
    totals = defaultdict(lambda:dict.fromkeys(counts,0))
    for row in rows:
        key = tuple(row[k] for k in fields)
        for name in counts:
            totals[key][name]+=row[name]
    return [dict(**dict(zip(fields,key,strict=True)),**values) for key,values in sorted(totals.items())]


def run(dest,mode):
    root = base()
    prior = root/f"J024-replay-{mode}"
    paths = replay.evidence(root,mode)
    inputs,initial = sources([*paths,prior]),driver()
    choice = replay.lock.choice(root,mode)
    meta = verify(prior)
    if meta["driver"]!=replay.driver() or meta["source"]!=sources(paths) or meta["choice"]!=choice:
        raise ValueError("Different predictions")
    selected = choice["policy"]
    proposals = root/f"J023-{mode}"
    replay.lock.audit.review.project.check(proposals,root,mode)
    held = replay.mix.folds(root,mode)
    cases = replay.cases
    events = replay.changes.registry.unique((r for r in tab(root/"J024-selection/histories.tsv")
                if r["mode"]==mode and r["policy"]==selected),("key","view"))
    if set(events)!=set(replay.lock.audit.WINDOWS):
        raise ValueError("Incomplete held-development observations")
    dest.mkdir()
    records,scopes,clock = [],[],{}
    for key in cases.KEYS:
        with timed(clock,key):
            for obs in cases.observed(root,key,mode):
                d = obs.design
                tag = dict(mode=mode,panel=key[0],key=key,view=d.view,scale=obs.rates["rate"])
                p = replay.app.risk.evidence(replay.mix.scores(root,held,d),d.called,choice["method"])
                original = events.pop((key,d.view))
                with np.load(proposals/f"{key}-{d.view}.npz",allow_pickle=False) as values:
                    i, = np.flatnonzero(values["names"]==selected)
                    table_events = values["events"][i]
                    group = values["groups"][i]
                n = logic.ancestry.verify(d,logic.assignment.prepare(d,"linked"),group,table_events)
                if n!=int(original["edits"]):
                    raise ValueError("Different number of changed blocks")
                a,b = logic.diagnose(obs,p,table_events,choice,original)
                scopes.extend(dict(**tag,**r) for r in b)
                records.extend(dict(**tag,**r) for r in a)
    if events or initial!=driver() or inputs!=sources([*paths,prior]):
        raise ValueError("Incomplete or changed inputs")
    table(dest/"scopes.tsv",scopes)
    table(dest/"cells.tsv",records)
    fields = ("panel","mode")
    table(dest/"blocks.tsv",aggregate(scopes,(*fields,"objective"),("scopes","imperfect","target_errors")))
    for name in ("reason","objective"):
        table(dest/(name+".tsv"),aggregate(records,(*fields,"error",name),("residual","created")))
    finish(dest,clock,inputs,initial,choice=choice)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output")
    parser.add_argument("mode",choices=replay.cases.MODES)
    args = parser.parse_args()
    run(base()/args.output,args.mode)
