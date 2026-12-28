"""J015. Propose complete histories, without any evaluation labels."""
import argparse
from itertools import product

import numpy as np

from common import timed
from joint_evidence import base,code,finish,sources
from report import table
from witness_extract import MODES,VIEWS
import witness_cases as folds
import ancestry_opt as opt
import ancestry_propose as rules
import remote_cases as data
import remote_fit as fit
from remote_dense import SETS


def policies(mode):
    result = {"R138":dict(policy="R138",mode=mode,method="none",scope="none",t=0.,b=0.)}
    for method,t,b in product(SETS[mode],opt.T,opt.B):
        name = rules.policy_name(method,"linked",t,b)
        result[name] = dict(policy=name,mode=mode,method=method,scope="linked",t=t,b=b)
    return result


def driver():
    return code(__file__,rules,opt,data,fit)


def generate(dest,d,p):
    plan = policies(d.mode)
    blocks = rules.prepare(d,"linked")
    rows,groups,events = [],[],[]
    if set(p)!=set(SETS[d.mode]) or any(v.shape!=d.called.shape for v in p.values()):
        raise ValueError("Wrong prediction inputs")
    for key,params in plan.items():
        if key=="R138":
            continue
        outcome = rules.propose(d,blocks,p[params["method"]],params["t"],params["b"])
        groups.append(outcome.group)
        events.append(outcome.events)
        rows.append(dict(key=d.key,view=d.view,**params,blocks=len(blocks),
             replaced=outcome.replacements,ambiguous=outcome.ambiguous,
             greedy_splits=outcome.large,gain=outcome.gain))
    np.savez_compressed(dest/f"{d.key}-{d.view}.npz",
              names=np.asarray([r["policy"] for r in rows]),groups=np.array(groups),events=np.array(events))
    return rows


def run(dest,mode):
    root = base()
    files,held = fit.predictions(root,mode)
    before = driver()
    source = sources(files)
    dest.mkdir()
    clock,rows = {},[]
    for key in folds.DEV:
        folder = data.check(root,key,mode)
        for view in VIEWS:
            with timed(clock,f"{key}-{view}"):
                d = data.design(folder,key,view,mode)
                rows.extend(generate(dest,d,fit.scores(held,key,view,mode)))
    if before!=driver() or source!=sources(files):
        raise ValueError("Source drift")
    table(dest/"decisions.tsv",rows)
    finish(dest,clock,source,before,mode=mode,plan=policies(mode))


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output")
    parser.add_argument("mode",choices=MODES)
    arg = parser.parse_args()
    run(base()/arg.output,arg.mode)
