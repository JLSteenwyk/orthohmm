"""J005. Three nested evidence sets, fitted separately by mode and whole history."""
import argparse
from dataclasses import dataclass
import numpy as np
from sklearn.ensemble import HistGradientBoostingClassifier
from threadpoolctl import threadpool_limits

from common import timed
from joint_evidence import base,code,finish,sources
from report import table
import witness_cases as data
from witness_extract import MODES,VIEWS
from witness_features import FIELDS,SETS


PARAMS = dict(max_iter=90,learning_rate=.10,max_depth=4,max_leaf_nodes=12,
              min_samples_leaf=130,l2_regularization=5.,random_state=713,early_stopping=False)


@dataclass
class Sample:
    key: str
    view: str
    z: np.ndarray
    label: np.ndarray
    across: np.ndarray


def gather(root,keys,mode):
    for key in keys:
        for d,target in data.cases(root,key,mode):
            yield Sample(d.key,d.view,d.z,target,d.cross())


def training(rows,keys):
    expected = {(k,v) for k in keys for v in VIEWS}
    if ({(r.key,r.view) for r in rows}!=expected or len(rows)!=len(expected)
            or any(not len(r.label) or len(r.z)!=len(r.label) for r in rows)):
        raise ValueError("Training groups missing, duplicated or contaminated")
    z = np.concatenate([r.z for r in rows])
    label = np.concatenate([r.label for r in rows])
    weight = np.concatenate([np.full(len(r.label),len(z)/(len(r.label)*len(rows))) for r in rows])
    if not label.any() or label.all() or not np.isfinite(z).all():
        raise ValueError("No contrast in training data")
    return z,label,weight


def fit(z,target,weight,method):
    width = SETS[method]
    if not np.all(np.isfinite(z)) or not np.isclose(weight.mean(),1.):
        raise ValueError("Invalid features or weights")
    model = HistGradientBoostingClassifier(**PARAMS)
    model.fit(z[:,:width],target,sample_weight=weight)
    if list(model.classes_)!=[0,1] or model.n_iter_!=PARAMS["max_iter"]:
        raise ValueError("Learner settings differ")
    return model


def predict(model,z):
    if not len(z):
        return np.empty(0,np.float64)
    p = model.predict_proba(z[:,:model.n_features_in_])[:,1]
    if not np.isfinite(p).all() or p.min()<0 or p.max()>1:
        raise ValueError("Invalid predictions")
    return p


def error(record,p):
    for stratum,keep in [("within",~record.across),("across",record.across)]:
        n = int(keep.sum())
        y = record.label[keep].astype(float)
        q = p[keep]
        yield dict(stratum=stratum,n=n,positives=int(y.sum()),predicted=float(q.sum()),
                   squared_error=float(((y-q)**2).sum()),
                   brier=float(np.mean((y-q)**2)) if n else None)


def run(dest,idx,mode):
    dest.mkdir()
    driver = code(__file__,data)
    root = base()
    train,test = data.fold_keys(idx)
    paths = data.paths(root,data.DEV)
    source = sources(paths)
    clock,metrics,counts = {},[],[]
    with timed(clock,"read"):
        inputs = list(gather(root,train,mode))
        z,y,w = training(inputs,train)
        hold = list(gather(root,test,mode))
    for r in inputs+hold:
        counts.append(dict(fold=idx,mode=mode,key=r.key,view=r.view,
                      role="train" if r.key in train else "test",rows=len(r.label),
                      positives=int(r.label.sum()),across=int(r.across.sum())))
    with threadpool_limits(limits=1):
        for method in SETS:
            with timed(clock,method):
                model = fit(z,y,w,method)
                for record in hold:
                    p = predict(model,record.z)
                    np.save(dest/f"{record.key}-{record.view}-{method}.npy",p,allow_pickle=False)
                    for row in error(record,p):
                        metrics.append(dict(mode=mode,method=method,fold=idx,key=record.key,
                                            view=record.view,**row))
    if driver!=code(__file__,data) or sources(paths)!=source:
        raise ValueError("Source drift")
    table(dest/"fit.tsv",counts)
    table(dest/"error.tsv",metrics)
    finish(dest,clock,source,driver,params=PARAMS,sets=SETS,fields=FIELDS,mode=mode,
           fold=idx,train=train,test=test)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output")
    parser.add_argument("index",type=int,choices=range(4))
    parser.add_argument("mode",choices=MODES)
    arg = parser.parse_args()
    run(base()/arg.output,arg.index,arg.mode)
