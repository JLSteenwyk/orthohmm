"""J022. Equal-weight histories, out-of-fold estimates on D and U, no other inputs."""
import argparse
from dataclasses import dataclass

import numpy as np
from threadpoolctl import threadpool_limits

import mixed_cases as cases
from common import task_cpus,timed
from joint_evidence import base,code,finish,sources,verify
from joint_scores import tab
from report import table
import freeze_development as fit


@dataclass
class Example:
    key: str
    view: str
    z: np.ndarray
    y: np.ndarray
    status: np.ndarray
    called: np.ndarray


def partition(index):
    if index not in range(4):
        raise ValueError("Unknown fold")
    test = tuple(k for k in cases.KEYS if int(k[1:]) in (index,7-index))
    train = tuple(k for k in cases.KEYS if k not in test)
    if (len(train)!=12 or len(test)!=4 or len(set(train+test))!=16
            or tuple(k for k in test if k in cases.D)!=cases.grouped.FOLDS[index]):
        raise ValueError("Contaminated folds")
    return train,test


def example(root,key,view,mode):
    if mode not in cases.MODES or view not in cases.views(key):
        raise ValueError("Not in development")
    folder = root/f"J021-{key}"
    with np.load(cases.file(folder,view,mode),allow_pickle=False) as f:
        y = np.load(folder/f"{view}-{mode}-label.npy",allow_pickle=False)
        obj = Example(key,view,f["z"],y,f["strata"],f["called"])
    if (obj.z.shape!=(len(obj.y),len(cases.FIELDS[mode])) or obj.status.shape!=y.shape
            or obj.called.shape!=y.shape or y.dtype!=bool or obj.called.dtype!=bool):
        raise ValueError("Training sample shape or type")
    return obj


def training(panel,train):
    items = [(r.key,r.view) for r in panel]
    if (len(set(train))!=len(train) or items!=[(k,v) for k in train for v in cases.views(k)]
            or not len(items) or any(len(r.z)!=len(r.y) or not len(r.y) for r in panel)):
        raise ValueError("Training coverage changed or contaminated")
    y = np.concatenate([r.y for r in panel])
    total = len(y)/len(train)
    weights = np.concatenate([np.full(len(r.y),total/(len(r.y)*len(cases.views(r.key)))) for r in panel])
    if y.all() or not y.any() or not np.isclose(weights.sum(),len(y)):
        raise ValueError("Invalid training labels or weights")
    return np.concatenate([r.z for r in panel]),y,weights


def collect(root,train,mode):
    return training([example(root,k,v,mode) for k in train for v in cases.views(k)],train)


def source_files(root):
    return [root/f"J021-{k}" for k in cases.KEYS]+[root/"J020-audit"]


def audit(root):
    files = source_files(root)
    s = cases.shift
    meta = verify(files[-1])
    if meta["source"]!=sources(s.paths(root)) or meta["driver"]!=s.driver():
        raise ValueError("Inconsistent U decomposition")
    records = list(tab(files[-1]/"changes.tsv"))
    for mode,expected in (("seq",(17429,4119,81902)),("phy",(34518,11766,5665))):
        active = [r for r in records if r["mode"]==mode and r["by"]=="view"]
        if tuple(sum(int(r[k]) for r in active) for k in
                 ("lost_tp","indirect_lost_tp","removed_fp"))!=expected:
            raise ValueError("J020 does not confirm the motivation")
    for k in cases.KEYS:
        cases.checked(root,k)


def driver():
    return {**cases.driver(),**code(__file__,fit,fit.codec,fit.tables,fit.witness,fit.ancestry)}


def bins(item,p):
    for label in np.unique(item.status):
        for base_call in (False,True):
            mask = (item.status==label)&(item.called==base_call)
            if not mask.any():
                continue
            v,y = p[mask],item.y[mask]
            yield dict(key=item.key,view=item.view,stratum=label,prior=int(base_call),
                       count=len(y),positives=int(y.sum()),expected=float(v.sum()),
                       brier=float(np.square(v-y).mean()),baseline=float(np.mean(y!=base_call)))


def score_file(path,key,view,method):
    return path/f"{key}-{view}-{method}.npy"


def run(dest,idx,mode):
    if task_cpus()!=1 or mode not in cases.MODES:
        raise ValueError("Require one thread per development model")
    root = base()
    initial,source = driver(),sources(source_files(root))
    train,test = partition(idx)
    clock,results = {},[]
    dest.mkdir()
    with timed(clock,"audit"):
        audit(root)
    with timed(clock,"read"):
        z,y,w = collect(root,train,mode)
    with threadpool_limits(limits=1):
        for method,width in cases.SETS[mode].items():
            with timed(clock,method):
                model = fit.ancestry.fit(z,y,w,width)
                numbers = fit.codec.pack(model)
                fit.tables.validate(numbers,width)
                np.savez_compressed(dest/f"{method}.npz",**numbers)
                for key in test:
                    for v in cases.views(key):
                        obj = example(root,key,v,mode)
                        p = fit.witness.predict(model,obj.z)
                        if not np.array_equal(p,fit.tables.score(numbers,obj.z,width)):
                            raise ValueError("Numeric model disagrees on held inputs")
                        np.save(score_file(dest,key,v,method),p,allow_pickle=False)
                        results.extend(dict(mode=mode,fold=idx,method=method,**row) for row in bins(obj,p))
    if driver()!=initial or sources(source_files(root))!=source:
        raise ValueError("Sources changed")
    table(dest/"diagnostics.tsv",results)
    finish(dest,clock,source,initial,mode=mode,train=train,test=test,fold=idx,rows=len(y),
           positives=int(y.sum()),fields=cases.FIELDS[mode],sets=cases.SETS[mode],
           params=fit.witness.PARAMS,target="founder" if mode=="seq" else "ortholog")


def paths(root,mode):
    return source_files(root)+[root/f"J022-{mode}-{i}" for i in range(4)]


def folds(root,mode):
    held = {}
    for i in range(4):
        train,test = partition(i)
        folder = root/f"J022-{mode}-{i}"
        m = verify(folder)
        if (m["mode"]!=mode or m["driver"]!=driver() or m["source"]!=sources(source_files(root))
                or m["params"]!=fit.witness.PARAMS or tuple(m["fields"])!=cases.FIELDS[mode]
                or m["fold"]!=i or tuple(m["train"])!=train or tuple(m["test"])!=test
                or m["sets"]!=cases.SETS[mode]):
            raise ValueError("Inconsistent mixed held scores")
        for key in test:
            if key in held:
                raise ValueError("Overlapping held histories")
            held[key] = folder
    if set(held)!=set(cases.KEYS):
        raise ValueError("Missing held scores")
    return held


def scores(root,held,d):
    with np.load(cases.file(root/f"J021-{d.key}",d.view,d.mode),allow_pickle=False) as f:
        if not np.array_equal(f["codes"],d.code()) or not np.array_equal(f["called"],d.called):
            raise ValueError("Changed interaction order")
    return {m:np.load(score_file(held[d.key],d.key,d.view,m),allow_pickle=False)
            for m in cases.SETS[d.mode]}


if __name__=="__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("output")
    ap.add_argument("fold",type=int,choices=range(4))
    ap.add_argument("mode",choices=cases.MODES)
    args = ap.parse_args()
    run(base()/args.output,args.fold,args.mode)
