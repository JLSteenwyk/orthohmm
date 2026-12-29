"""J045: learn clean whole-scope interventions with exclusions at three levels."""
import argparse
from collections import Counter
from dataclasses import dataclass

import numpy as np
from sklearn.ensemble import HistGradientBoostingClassifier
from threadpoolctl import threadpool_limits

from common import task_cpus,timed
from joint_evidence import base,code,finish,sources,verify
from report import table
import scope_examples as ex
from scope_examples import mix,evidence,cases,inner


PARAMS = dict(max_depth=2,max_leaf_nodes=4,learning_rate=.08,max_iter=60,l2_regularization=2.,
              min_samples_leaf=16,random_state=713,early_stopping=False)
WEIGHTS = ("equal","sqrt")
codec,tables = mix.fit.codec,mix.fit.tables


@dataclass
class Item:
    key: str
    view: str
    z: np.ndarray
    y: np.ndarray
    changes: np.ndarray


def example(folder,key,view,mode):
    ev,_,_ = ex.sample(folder,key,view,mode)
    cells = np.load(folder/f"{key}-{view}-counts.npy",allow_pickle=False)
    y = ex.clean(cells)
    if not np.array_equal(cells.sum(1),ev.counts):
        raise ValueError("Edits and labels disagree")
    return Item(key,view,ev.features,y,ev.counts)


def training(panel,keys,choice):
    order = [(k,v) for k in keys for v in cases.views(k)]
    views = Counter(r.key for r in panel if len(r.y))
    if (not len(keys) or len(set(keys))!=len(keys) or choice not in WEIGHTS
            or [(r.key,r.view) for r in panel]!=order or set(keys)!=set(views)):
        raise ValueError("Missing history, duplicated examples or wrong weights")
    weights = []
    for r in panel:
        if (r.y.dtype!=bool or r.changes.shape!=r.y.shape or len(r.z)!=len(r.y)
                or not np.isfinite(r.z).all() or r.changes.dtype.kind!="i" or (r.changes<=0).any()):
            raise ValueError("Invalid training example")
        if not len(r.y):
            continue
        a = np.ones(len(r.y)) if choice=="equal" else np.sqrt(r.changes.astype(float))
        weights.append(a/(a.sum()*views[r.key]))
    y = np.concatenate([r.y for r in panel])
    w = np.concatenate(weights)*(len(y)/len(keys))
    if y.all() or not y.any() or len(y)<2*PARAMS["min_samples_leaf"] or not np.isclose(w.sum(),len(y)):
        raise ValueError("Insufficient training support")
    return np.concatenate([r.z for r in panel]),y,w


def learn(dest,mode,choice,train,keys):
    z,y,w = training(train,keys,choice)
    width = len(evidence.FIELDS[mode])
    if z.shape!=(len(y),width):
        raise ValueError("Unexpected evidence matrix")
    model = HistGradientBoostingClassifier(**PARAMS).fit(z,y,sample_weight=w)
    if model.n_iter_!=PARAMS["max_iter"] or model.classes_.tolist()!=[False,True]:
        raise ValueError("Wrong rounds or class order")
    data = codec.pack(model)
    tables.validate(data,width)
    path = dest/(choice+".npz")
    np.savez_compressed(path,**data)
    with np.load(path,allow_pickle=False) as f:
        numeric = dict(f)
    prior = float(np.average(y,weights=w))
    return model,numeric,dict(n=len(y),positives=int(y.sum()),prior=prior,raw_prior=float(y.mean()))


def predict(item,model,numeric):
    p = mix.fit.witness.predict(model,item.z)
    if not np.array_equal(p,tables.score(numeric,item.z,model.n_features_in_)):
        raise ValueError("Numeric scope scores disagree")
    return p


def diagnostics(r,p,prior):
    if r.y.shape!=p.shape or not ((p>=0.)&(p<=1.)).all() or not 0<prior<1:
        raise ValueError("Invalid calibration data")
    y = r.y.astype(float)
    bins = np.minimum((p*10).astype(int),9)
    for bucket in range(-1,10):
        sel = bins==bucket if bucket>=0 else np.ones(len(p),bool)
        if bucket>=0 and not sel.any():
            continue
        obs,q = y[sel],p[sel]
        yield dict(key=r.key,view=r.view,bucket=bucket,n=len(obs),clean=int(obs.sum()),
                   predicted=float(q.sum()),sse=float(((q-obs)**2).sum()),
                   sse_prevalence=float(((prior-obs)**2).sum()),sse_abstain=float((obs**2).sum()),
                   links=int(r.changes[sel].sum()))


def driver():
    return {**ex.driver(),**code(__file__,codec,tables)}


def recipe(root,idx,mode):
    return dict(**ex.settings(root,idx,mode),params=PARAMS,weighting=list(WEIGHTS))


def confirm(root,idx,mode):
    folder = inner.folder(root,"J045",idx,mode)
    proof = verify(folder)
    if (proof["source"]!=sources([ex.check(root,idx,mode)]) or proof["driver"]!=driver()
            or proof["settings"]!=recipe(root,idx,mode) or set(proof["priors"])!=set(WEIGHTS)):
        raise ValueError("Forecast or source changed")
    return folder


def run(idx,mode):
    if task_cpus()!=1:
        raise ValueError("One thread per model")
    root = base()
    source = ex.check(root,idx,mode)
    initial,files,meta = driver(),sources([source]),recipe(root,idx,mode)
    dest = inner.folder(root,"J045",idx,mode)
    dest.mkdir()
    clock,results,priors = {},[],{}
    with timed(clock,"input"):
        train,held = ([example(source,k,v,mode) for k in meta[block] for v in cases.views(k)]
                      for block in ("train","held"))
    for name in WEIGHTS:
        with timed(clock,name),threadpool_limits(limits=1):
            model,numeric,priors[name] = learn(dest,mode,name,train,meta["train"])
            # Predict first, measure calibration only after saving each held estimate.
            for r in held:
                path = mix.score_file(dest,r.key,r.view,name)
                p = predict(r,model,numeric)
                np.save(path,p,allow_pickle=False)
                if not np.array_equal(p,ex.nest.read(path,len(r.y))):
                    raise ValueError("Saved estimate changed")
                results.extend(dict(mode=mode,fold=idx,weight=name,**rec)
                             for rec in diagnostics(r,p,priors[name]["prior"]))
    if files!=sources([source]) or initial!=driver():
        raise ValueError("Source changed while scoring")
    table(dest/"calibration.tsv",results)
    finish(dest,clock,files,initial,settings=meta,priors=priors)


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("fold",type=int,choices=range(4))
    p.add_argument("mode",choices=cases.MODES)
    args = p.parse_args()
    run(args.fold,args.mode)
