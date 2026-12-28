"""J008. Cross-fitted prediction over observed family scopes."""
import argparse
from dataclasses import dataclass

import numpy as np
from sklearn.ensemble import HistGradientBoostingClassifier
from threadpoolctl import threadpool_limits

from common import timed
from joint_evidence import base,code,finish,sources
from report import table
import witness_cases as folds
import witness_learn as learner
from witness_extract import MODES
import ancestry_cases as data
from ancestry_features import FIELDS,SETS


@dataclass
class Sample:
    key: str
    view: str
    z: np.ndarray
    label: np.ndarray
    strata: np.ndarray
    called: np.ndarray


def sample(obs):
    d = obs.design
    return Sample(d.key,d.view,d.z,data.target(obs),data.strata(d),d.called)


def gather(root,keys,mode):
    return [sample(obs) for key in keys for obs in data.cases(root,key,mode)]


def fit(z,y,weight,width):
    if (width<1 or width>z.shape[1] or not np.isclose(weight.mean(),1.) or
            not np.isfinite(z).all() or (weight<=0).any()):
        raise ValueError("Invalid training data")
    model = HistGradientBoostingClassifier(**learner.PARAMS)
    model.fit(z[:,:width],y,sample_weight=weight)
    if list(model.classes_)!=[0,1] or model.n_iter_!=learner.PARAMS["max_iter"]:
        raise ValueError("Unexpected learner")
    return model


def diagnose(item,p):
    for stratum in np.unique(item.strata):
        keep = item.strata==stratum
        y,pred = item.label[keep].astype(float),p[keep]
        prev = item.called[keep].astype(float)
        yield dict(stratum=stratum,n=int(keep.sum()),positives=int(y.sum()),
                   called=int(prev.sum()),probability=float(pred.sum()),
                   squared_error=float(((pred-y)**2).sum()),brier=float(((pred-y)**2).mean()),
                   baseline_squared=float(((prev-y)**2).sum()))


def driver():
    return code(__file__,data,folds,learner)


def run(dest,idx,mode):
    root = base()
    dest.mkdir()
    launch = driver()
    train,test = folds.fold_keys(idx)
    inputs = data.paths(root,folds.DEV)
    source = sources(inputs)
    clock,diagnostics,sizes = {},[],[]
    with timed(clock,"load"):
        rows = gather(root,train,mode)
        z,y,w = learner.training(rows,train)
        hold = gather(root,test,mode)
        for r in rows+hold:
            sizes.append(dict(fold=idx,mode=mode,role="train" if r.key in train else "test",
                   key=r.key,view=r.view,n=len(r.label),positives=int(r.label.sum()),
                   called=int(r.called.sum())))
        del rows
    with threadpool_limits(limits=1):
        for method,width in SETS[mode].items():
            with timed(clock,method):
                model = fit(z,y,w,width)
                for item in hold:
                    p = learner.predict(model,item.z)
                    np.save(dest/f"{item.key}-{item.view}-{method}.npy",p,allow_pickle=False)
                    for row in diagnose(item,p):
                        diagnostics.append(dict(mode=mode,method=method,fold=idx,
                                           key=item.key,view=item.view,**row))
    if driver()!=launch or sources(inputs)!=source:
        raise ValueError("Changed fit code or inputs")
    table(dest/"fit.tsv",sizes)
    table(dest/"diagnostics.tsv",diagnostics)
    finish(dest,clock,source,launch,params=learner.PARAMS,sets=SETS[mode],fields=FIELDS[mode],
           mode=mode,fold=idx,train=train,test=test,target="founder" if mode=="seq" else "ortholog")


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output")
    parser.add_argument("index",type=int,choices=range(4))
    parser.add_argument("mode",choices=MODES)
    args = parser.parse_args()
    run(base()/args.output,args.index,args.mode)
