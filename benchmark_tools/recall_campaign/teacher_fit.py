"""R207: fit only on tree decisions; downstream reference scoring is separate."""
import os
import sys
from types import SimpleNamespace

import numpy as np
import sklearn
from sklearn.ensemble import HistGradientBoostingClassifier
from sklearn.metrics import brier_score_loss,roc_auc_score,average_precision_score

from common import REC,write,digest,timed
from report import table
from screen_combine import cache
from teacher_evidence import NAMES

SEED=61125
LEVELS=(.8,.9,.95,.98,.99,.995,.999)
TOPO=("distance_rank_low","distance_rank_high","inner_support","inner_conflict",
      "outer_support","outer_conflict")
OPTIONS=("local","all","parent")


def separate(indices):
    unique=np.unique(indices)
    if len(unique)<5:
        raise ValueError("Insufficient parent groups")
    validation=np.random.default_rng(SEED).permutation(unique)[:len(unique)//5]
    use=~np.isin(indices,validation)
    return use


def fit(x,y,parent,mode):
    model=HistGradientBoostingClassifier(max_iter=80,learning_rate=.1,
                  max_leaf_nodes=15,min_samples_leaf=80,early_stopping=False,random_state=SEED)
    weights=None
    if mode=="parent":
        _,ix,n=np.unique(parent,return_inverse=True,return_counts=True)
        weights=1./np.sqrt(n[ix])
        weights/=weights.mean()
    return model.fit(x,y,sample_weight=weights)


def bins(mode,y,held,target):
    for threshold in LEVELS:
        keep=held>=threshold
        n=int(keep.sum())
        count=int(y[keep].sum())
        yield dict(method=mode,cutoff=threshold,held=len(y),inferred=int(y.sum()),
                   selected=n,agreement=count,disagree=n-count,ppv=count/n if n else None,
                   recall=count/int(y.sum()),recipient=len(target),
                   predicted=int((target>=threshold).sum()))


def evaluate(source,recipient,dest,clock):
    group=source["parents"]
    if np.intersect1d(group,recipient["parents"]).size:
        raise ValueError("Teacher also appears as recipient")
    train=separate(group)
    y=source["labels"]
    valid=y[~train]
    audit=[]
    scores=[]
    shift=[]
    forecasts={}
    for j,name in enumerate(NAMES):
        v=source["features"][train,j]
        out=recipient["features"][:,j]
        lo,med,hi=np.quantile(v,[.01,.5,.99])
        shift.append(dict(feature=name,q01=lo,q50=med,q99=hi,target_median=np.median(out),
                         target_outside_1_99=np.mean((out<lo)|(out>hi)),
                         target_unseen=np.mean((out<v.min())|(out>v.max()))))
    for mode in OPTIONS:
        with timed(clock,mode):
            cols=[j for j,v in enumerate(NAMES) if mode!="local" or v not in TOPO]
            x=source["features"][:,cols]
            model=fit(x[train],y[train],group[train],mode)
            held=model.predict_proba(x[~train])[:,1]
            target=model.predict_proba(recipient["features"][:,cols])[:,1]
            forecasts[mode]=target
            np.testing.assert_array_equal(held,model.predict_proba(x[~train])[:,1])
            scores.append(dict(method=mode,train_rows=int(train.sum()),test_rows=len(valid),
                train_parents=len(np.unique(group[train])),held_parents=len(np.unique(group[~train])),
                positive=float(valid.mean()),auroc=roc_auc_score(valid,held),
                average_precision=average_precision_score(valid,held),brier=brier_score_loss(valid,held)))
            audit.extend(bins(mode,valid,held,target))
            print(mode,scores[-1],flush=True)
    np.savez(dest/"predictions.npz",pairs=recipient["pairs"],prior=recipient["prior"],**forecasts)
    table(dest/"held.tsv",scores)
    table(dest/"bins.tsv",audit)
    table(dest/"shift.tsv",shift)


def run(name,dest):
    dest.mkdir()
    clock={}
    stub=SimpleNamespace(name=name)
    with timed(clock,"input"):
        source,recipient=(cache(stub,"R206",k) for k in ("teacher","target"))
    evaluate(source,recipient,dest,clock)
    write(dest/"verified.json",dict(dataset=name,job=os.environ["SLURM_JOB_ID"],clock=clock,
            source=digest(__file__),sklearn=sklearn.__version__,numpy=np.__version__,seed=SEED,
            files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
