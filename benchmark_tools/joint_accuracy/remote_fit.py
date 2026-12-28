"""J014. Cross-fit on J013 after verification of selective native evidence."""
import argparse

import numpy as np
from threadpoolctl import threadpool_limits

from common import timed
from joint_evidence import base,code,finish,sources,verify
from report import table
from witness_extract import MODES
import witness_cases as folds
import witness_learn as learner
import ancestry_learn as models
import remote_cases as data
import remote_dense as evidence


def driver():
    return code(__file__,data,evidence,folds,learner,models)


def inputs(root):
    originals = data.paths(root,folds.DEV)
    results = root/"J013-main"
    seal = verify(results)
    checks = originals+[root/f"J011-{key}" for key in folds.DEV]
    if tuple(seal["keys"])!=folds.DEV or seal["source"]!=sources(checks):
        raise ValueError("Local score checks incomplete")
    # Use only the verification receipt: not the diagnostic scores or reach.
    return originals+[results]


def observe(root,keys,mode):
    return [models.sample(obs) for key in keys for obs in data.cases(root,key,mode)]


def run(dest,idx,mode):
    root = base()
    before = driver()
    files = inputs(root)
    source = sources(files)
    train,test = folds.fold_keys(idx)
    dest.mkdir()
    clock,counts,diagnostics = {},[],[]
    with timed(clock,"read"):
        rows = observe(root,train,mode)
        z,y,w = learner.training(rows,train)
        hold = observe(root,test,mode)
        for r in rows+hold:
            counts.append(dict(fold=idx,mode=mode,role="train" if r.key in train else "test",
                   key=r.key,view=r.view,n=len(r.label),positives=int(r.label.sum()),
                   called=int(r.called.sum())))
        del rows
    with threadpool_limits(limits=1):
        for method,width in evidence.SETS[mode].items():
            with timed(clock,method):
                model = models.fit(z,y,w,width)
                for item in hold:
                    p = learner.predict(model,item.z)
                    np.save(dest/f"{item.key}-{item.view}-{method}.npy",p,allow_pickle=False)
                    for row in models.diagnose(item,p):
                        diagnostics.append(dict(mode=mode,method=method,fold=idx,key=item.key,
                                            view=item.view,**row))
    if before!=driver() or sources(files)!=source:
        raise ValueError("Changed inputs")
    table(dest/"fit.tsv",counts)
    table(dest/"diagnostics.tsv",diagnostics)
    finish(dest,clock,source,before,mode=mode,fold=idx,train=train,test=test,params=learner.PARAMS,
           fields=evidence.FIELDS[mode],sets=evidence.SETS[mode],target="founder" if mode=="seq" else "ortholog")


def predictions(root,mode):
    files = inputs(root)
    source = sources(files)
    held = {}
    for idx in range(len(folds.FOLDS)):
        path = root/f"J014-{mode}-{idx}"
        seal = verify(path)
        train,test = folds.fold_keys(idx)
        if (seal["mode"]!=mode or seal["fold"]!=idx or tuple(seal["test"])!=test or
                tuple(seal["train"])!=train or seal["source"]!=source or
                seal["params"]!=learner.PARAMS or seal["sets"]!=evidence.SETS[mode] or
                tuple(seal["fields"])!=evidence.FIELDS[mode] or seal["driver"]!=driver()):
            raise ValueError("Different scoring policy")
        files.append(path)
        for key in test:
            if key in held:
                raise ValueError("Fold leakage")
            held[key] = path
    if sorted(held)!=sorted(folds.DEV):
        raise ValueError("Incomplete out-of-fold scores")
    return files,held


def scores(held,key,view,mode):
    return {m:np.load(held[key]/f"{key}-{view}-{m}.npy",allow_pickle=False)
            for m in evidence.SETS[mode]}


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output")
    parser.add_argument("index",type=int,choices=range(4))
    parser.add_argument("mode",choices=MODES)
    arg = parser.parse_args()
    run(base()/arg.output,arg.index,arg.mode)
