"""J009. Generate blinded whole-block hypotheses from out-of-fold scores."""
import argparse
import numpy as np

from common import timed
from joint_evidence import base,code,finish,sources,verify
from report import table
from witness_extract import MODES,VIEWS
import witness_cases as folds
import ancestry_cases as data
import ancestry_features as features
import ancestry_learn as fit
import ancestry_propose as algorithm
import ancestry_opt as opt


def predictions(root,mode):
    inputs = data.paths(root,folds.DEV)
    source = sources(inputs)
    held = {}
    for idx in range(len(folds.FOLDS)):
        dest = root/f"J008-{mode}-{idx}"
        seal = verify(dest)
        train,test = folds.fold_keys(idx)
        if (seal["mode"]!=mode or seal["fold"]!=idx or tuple(seal["test"])!=test or
                tuple(seal["train"])!=train or seal["source"]!=source or
                seal["params"]!=fit.learner.PARAMS or seal["sets"]!=features.SETS[mode] or
                tuple(seal["fields"])!=features.FIELDS[mode] or seal["driver"]!=fit.driver()):
            raise ValueError("Changed training, evaluation or evidence source")
        inputs.append(dest)
        for key in test:
            if key in held:
                raise ValueError("Overlapping predictions")
            held[key] = dest
    if sorted(held)!=sorted(folds.DEV):
        raise ValueError("Incomplete prediction set")
    return inputs,held


def driver():
    return code(__file__,data,features,algorithm,opt)


def write_decisions(dest,d,scores):
    if set(scores)!=set(features.SETS[d.mode]) or any(
            p.shape!=d.called.shape for p in scores.values()):
        raise ValueError("Unexpected scoring inputs")
    records,groups,events = [],[],[]
    for tag,h in algorithm.generate(d,scores):
        records.append(dict(key=d.key,view=d.view,mode=d.mode,**tag))
        groups.append(h.group)
        events.append(h.events)
    if (len({r["policy"] for r in records})!=len(scores)*len(algorithm.POLICIES) or
            len(groups)!=len(records) or len(events)!=len(records)):
        raise ValueError("Incomplete projection grid")
    np.savez_compressed(dest/f"{d.key}-{d.view}.npz",
                        names=np.asarray([r["policy"] for r in records]),
                        groups=np.asarray(groups),events=np.asarray(events))
    return records


def run(dest,mode):
    root = base()
    inputs,held = predictions(root,mode)
    dest.mkdir()
    source,initial = sources(inputs),driver()
    clock,rows = {},[]
    for key in folds.DEV:
        folder = root/("J008b-"+key)
        for view in VIEWS:
            with timed(clock,f"{key}-{view}"):
                d = data.load_design(folder,key,view,mode)
                scores = {name:np.load(held[key]/f"{key}-{view}-{name}.npy",allow_pickle=False)
                          for name in features.SETS[mode]}
                rows.extend(write_decisions(dest,d,scores))
    if source!=sources(inputs) or initial!=driver():
        raise ValueError("Source drift")
    table(dest/"decisions.tsv",rows)
    finish(dest,clock,source,initial,mode=mode,scopes=algorithm.SCOPES,
           thresholds=opt.T,inertia=opt.B,quantum=opt.SCALE,exact=opt.EXACT)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output")
    parser.add_argument("mode",choices=MODES)
    arg = parser.parse_args()
    run(base()/arg.output,arg.mode)
