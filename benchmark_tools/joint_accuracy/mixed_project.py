"""J023. Seal all mixed-history decisions before scoring with labels."""
import argparse
import numpy as np

import mixed_fit as study
from mixed_fit import cases
from common import task_cpus,timed
from joint_evidence import base,code,finish,sources,verify
from report import table
import risk_projection as risk


def driver():
    return {**study.driver(),**code(__file__,risk,risk.rules.opt)}


def stream(dest,d,scores):
    profiles,groups,events = [],[],[]
    for row,trial in risk.grid(d,scores):
        profiles.append(row)
        groups.append(trial.group)
        events.append(trial.events)
    if len(profiles)!=39 or len({r["policy"] for r in profiles})!=39:
        raise ValueError("Incomplete projection")
    np.savez_compressed(dest/f"{d.key}-{d.view}.npz",names=np.array([r["policy"] for r in profiles]),
                  groups=np.array(groups),events=np.array(events))
    return profiles


def run(dest,mode):
    if mode not in cases.MODES or task_cpus()!=1:
        raise ValueError("Invalid projection request")
    root = base()
    data = study.paths(root,mode)
    source,initial = sources(data),driver()
    dest.mkdir()
    clock,rows = {},[]
    with timed(clock,"audit"):
        study.audit(root)
        held = study.folds(root,mode)
    for key in cases.KEYS:
        with timed(clock,key):
            for view in cases.views(key):
                d = cases.design(root,key,view,mode)
                rows.extend(stream(dest,d,study.scores(root,held,d)))
    if driver()!=initial or sources(data)!=source:
        raise ValueError("Changed projection data")
    table(dest/"decisions.tsv",rows)
    finish(dest,clock,source,initial,mode=mode,plan=risk.policies(mode))


def check(path,root,mode):
    m = verify(path)
    if (m["mode"]!=mode or m["driver"]!=driver() or m["source"]!=sources(study.paths(root,mode))
            or m["plan"]!=risk.policies(mode)):
        raise ValueError("Not the registered projection")


if __name__=="__main__":
    args = argparse.ArgumentParser(description=__doc__)
    args.add_argument("output")
    args.add_argument("mode",choices=cases.MODES)
    cfg = args.parse_args()
    run(base()/cfg.output,cfg.mode)
