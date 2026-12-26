"""R393. Fit only on synthetic calls; serialize numeric split tables, not Python models."""
from collections import defaultdict
import os
import sys

import numpy as np
import sklearn
from scipy.special import expit
from sklearn.ensemble import HistGradientBoostingClassifier
from sklearn.metrics import average_precision_score, brier_score_loss, roc_auc_score

import calibration_pairs as pairs
from common import HERE, REC, digest, timed, write
from panel import rows
from partial_review import source
from report import table

CUTS = (.97,.99,.995,.999,.9995)
ARMS = ("pairs","family")
STRATA = {(n,c) for n in (16,56) for c in ("moderate","accelerated")}
SEED = 61125


def cases():
    seen = set()
    for r in rows(HERE/"R392b_jobs.tsv"):
        tag = r["dataset"]
        folder = REC / ("results/R392b-"+tag)
        item = source(folder,r["sha256"])
        if (item["code"]!=digest(pairs.__file__) or tuple(item["fields"])!=pairs.FIELDS or
                item["dataset"]!=tag):
            raise ValueError("Feature drift")
        for report in rows(folder/"cases.tsv"):
            n,i,c = int(report["taxa"]), int(report["draw"]), report["condition"]
            seed = int(report["seed"])
            if ((n,i,c) in seen or pairs.design.identify(n,i)!=tag or (n,c) not in STRATA or
                    pairs.design.panel.SEEDS[n][i]!=seed):
                raise ValueError("Repeated or ineligible generator")
            seen.add((n,i,c))
            with np.load(folder/(c+".npz")) as z:
                x, y, g = z["features"], z["labels"], z["parent"]
                if (x.shape!=(len(y),len(pairs.FIELDS)) or not np.isfinite(x).all() or
                    len(y)!=int(report["calls"]) or y.sum()!=int(report["positives"]) or
                    len(g)!=len(y) or set(z.files)!={"keys","features","parent","labels"}):
                    raise ValueError("Wrong feature table")
                yield n,i,c,seed,x,y,g
    if seen!={(n,i,c) for n,c in STRATA for i in range(6)}:
        raise ValueError("Unbalanced histories")


def training(data):
    train = [r for r in data if r[1]<4]
    hold = [r for r in data if r[1]>=4]
    if set(r[3] for r in train).intersection(r[3] for r in hold):
        raise ValueError("Mixed rates from same history")
    x = np.vstack([r[4] for r in train])
    y = np.concatenate([r[5] for r in train])
    weights = np.concatenate([1./np.bincount(r[6])[r[6]] for r in train])
    if len(np.unique(y))!=2 or len(weights)!=len(x):
        raise ValueError("Not a binary sample")
    return x,y,weights/weights.mean(),hold


def counts(y,score,threshold):
    keep = score>=threshold
    tp = int(y[keep].sum())
    fp = int(keep.sum())-tp
    fn = int(y.sum())-tp
    tn = int(len(y))-tp-fp-fn
    return dict(tp=tp,fp=fp,fn=fn,tn=tn,precision=tp/(tp+fp) if tp+fp else None,
                retained=tp/(tp+fn) if tp+fn else None,
                f1=2*tp/(2*tp+fp+fn) if tp+fp+fn else None)


def choose(results):
    test = defaultdict(dict)
    for r in results:
        key = r["weight"],r["cut"]
        cell = r["taxa"],r["condition"]
        if cell in test[key]:
            raise ValueError("Duplicate stratum")
        test[key][cell] = (r["tp"],r["fp"])
    acceptable = []
    for (arm,cut),cells in test.items():
        if set(cells)!=STRATA:
            raise ValueError("Missing validation stratum")
        if all(tp+fp>=50 and 200*tp>=199*(tp+fp) for tp,fp in cells.values()):
            acceptable.append((sum(t for t,f in cells.values()),-sum(f for t,f in cells.values()),cut,arm))
    if not acceptable:
        return None
    tp,neg,cut,arm = max(acceptable)
    return dict(weight=arm,cut=cut,tp=tp,fp=-neg)


def pack(model):
    # Keep a portable numeric representation and check it against live predictions.
    result = dict(intercept=np.atleast_1d(model._baseline_prediction).ravel())
    trees = [v[0].nodes for v in model._predictors]
    result["sizes"] = np.array([len(t) for t in trees],np.int32)
    for field in ("feature_idx","num_threshold","left","right","is_leaf","value"):
        result[field] = np.concatenate([t[field] for t in trees])
    return result


def score(x,data):
    if not np.isfinite(x).all():
        raise ValueError("Missing or non-finite feature")
    logit = np.full(len(x),float(data["intercept"][0]))
    indices = np.arange(len(x))
    offset = 0
    for count in data["sizes"]:
        node = np.full(len(x),offset,np.int32)
        for _ in range(int(count)+1):
            interior = data["is_leaf"][node]==0
            if not interior.any():
                break
            j = node[interior]
            v = x[indices[interior],data["feature_idx"][j]]
            child = np.where(v<=data["num_threshold"][j],data["left"][j],data["right"][j])
            if np.any(child>=count):
                raise ValueError("Out-of-tree child")
            node[interior] = child+offset
        else:
            raise ValueError("Not a finite tree")
        logit += data["value"][node]
        offset += int(count)
    if offset != len(data["value"]):
        raise ValueError("Mismatched model size")
    return expit(logit)


def run(dest):
    pairs.design.validate()
    clock, detail, grid, calibration = {},[],[],[]
    dest.mkdir()
    with timed(clock,"inputs"):
        x,y,weights,test = training(list(cases()))
        print("fit cases",len(y),"positive",y.sum(),flush=True)
    for arm in ARMS:
        with timed(clock,"fit_"+arm):
            model = HistGradientBoostingClassifier(max_iter=80,max_leaf_nodes=15,max_depth=5,
                   min_samples_leaf=80,early_stopping=False,random_state=SEED,learning_rate=.1)
            model.fit(x,y,sample_weight=weights if arm=="family" else None)
            state = pack(model)
            np.savez_compressed(dest/(arm+".npz"),**state)
        with timed(clock,"validate_"+arm):
            pooled = defaultdict(list)
            for n,i,c,seed,features,truth,parent in test:
                p = model.predict_proba(features)[:,1]
                # Verify exported numerical splits across all held-out examples.
                if not np.allclose(p,score(features,state),atol=1e-14,rtol=0):
                    raise ValueError("Prediction serialization mismatch")
                pooled[n,c].append((p,truth))
                for cut in (0.,*CUTS):
                    detail.append(dict(weight=arm,cut=cut,taxa=n,condition=c,seed=seed,**counts(truth,p,cut)))
            for (n,c),records in sorted(pooled.items()):
                if len(records)!=2:
                    raise ValueError("Wrong validation draws")
                p,truth = (np.concatenate(a) for a in zip(*records,strict=True))
                calibration.append(dict(weight=arm,taxa=n,condition=c,pairs=len(truth),ppv=truth.mean(),
                        mean_score=p.mean(),brier=brier_score_loss(truth,p),auroc=roc_auc_score(truth,p),
                        average_precision_error=average_precision_score(~truth,1-p)))
                for cut in CUTS:
                    grid.append(dict(weight=arm,cut=cut,taxa=n,condition=c,**counts(truth,p,cut)))
    choice = choose(grid)
    table(dest/"strata.tsv",grid)
    table(dest/"draws.tsv",detail)
    table(dest/"reliability.tsv",calibration)
    write(dest/"selection.json",dict(fitted=len(y),positive=int(y.sum()),selection=choice,
               weights=ARMS,cutoffs=CUTS,seed=SEED,sklearn=sklearn.__version__,fields=pairs.FIELDS))
    write(dest/"verified.json",dict(dataset="calibration",job=os.environ["SLURM_JOB_ID"],code=digest(__file__),
        build=digest(HERE/"R392b_jobs.tsv"), clock=clock, files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1])
