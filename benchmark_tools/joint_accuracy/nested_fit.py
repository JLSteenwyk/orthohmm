"""J036. First-stage scores excluded from both outer and inner folds."""
import argparse
from itertools import combinations

import numpy as np
from threadpoolctl import threadpool_limits

import mixed_fit as mix
from common import task_cpus,timed
from joint_evidence import base,code,finish,sources,verify
from report import table


cases,fit = mix.cases,mix.fit
PAIRS = tuple(combinations(range(4),2))
METHOD = "profile"


def partition(idx):
    if idx not in range(len(PAIRS)):
        raise ValueError("Unknown nested fit")
    a,b = PAIRS[idx]
    omit = set(mix.partition(a)[1]+mix.partition(b)[1])
    train = tuple(k for k in cases.KEYS if k not in omit)
    test = tuple(k for k in cases.KEYS if k in omit)
    if len(train)!=8 or len(test)!=8 or set(train)&set(test):
        raise ValueError("Incomplete double holdout")
    return train,test


def routing(outer):
    train,test = mix.partition(outer)
    indexes = {}
    for idx,pair in enumerate(PAIRS):
        if outer not in pair:
            continue
        learned,excluded = partition(idx)
        unused,inner = mix.partition(pair[1] if pair[0]==outer else pair[0])
        if (set(excluded)!=set(test+inner) or set(learned)!=set(train)-set(inner)
                or set(indexes)&set(inner)):
            raise ValueError("Leaking inner or outer label")
        indexes.update(dict.fromkeys(inner,idx))
    if set(indexes)!=set(train):
        raise ValueError("Missing held inputs")
    return indexes


def driver():
    return {**mix.driver(),**code(__file__)}


def metadata(idx,mode):
    train,test = partition(idx)
    return dict(mode=mode,fold=idx,excluded=list(PAIRS[idx]),train=list(train),
                test=list(test),method=METHOD,fields=list(cases.FIELDS[mode]),
                params=fit.witness.PARAMS,target="founder" if mode=="seq" else "ortholog")


def read(p,size):
    a = np.load(p,allow_pickle=False)
    if a.shape!=(size,) or a.dtype.kind!="f" or not np.all((a>=0.)&(a<=1.)):
        raise ValueError("Invalid first-stage scores")
    return a


def route_paths(root,outer,mode):
    return [root/f"J036-{mode}-{i}" for i in sorted(set(routing(outer).values()))]


def folders(root,outer,mode):
    paths = route_paths(root,outer,mode)
    index = routing(outer)
    links = {}
    for path,idx in zip(paths,sorted(set(index.values()))):
        m = verify(path)
        expected = metadata(idx,mode)
        if (m["source"]!=sources(mix.source_files(root)) or m["driver"]!=driver()
                or any(m[k]!=v for k,v in expected.items())):
            raise ValueError("Changed nested split or model")
        links[idx] = path
    train = {k:links[i] for k,i in index.items()}
    original = mix.folds(root,mode)
    test = {k:original[k] for k in mix.partition(outer)[1]}
    return train,test


def run(dest,idx,mode):
    if task_cpus()!=1 or mode not in cases.MODES:
        raise ValueError("One thread per nested fit")
    root = base()
    initial,source = driver(),sources(mix.source_files(root))
    train,test = partition(idx)
    width = cases.SETS[mode][METHOD]
    clock,stats = {},[]
    dest.mkdir()
    with timed(clock,"audit"):
        mix.audit(root)
    with timed(clock,"read"):
        z,y,w = mix.collect(root,train,mode)
    with timed(clock,"fit"),threadpool_limits(limits=1):
        model = fit.ancestry.fit(z,y,w,width)
        numbers = fit.codec.pack(model)
        fit.tables.validate(numbers,width)
        np.savez_compressed(dest/f"{METHOD}.npz",**numbers)
        with np.load(dest/f"{METHOD}.npz",allow_pickle=False) as f:
            reread = dict(f)
        for key in test:
            for view in cases.views(key):
                obj = mix.example(root,key,view,mode)
                p = fit.witness.predict(model,obj.z)
                if not np.array_equal(p,fit.tables.score(reread,obj.z,width)):
                    raise ValueError("Numeric double-holdout mismatch")
                path = mix.score_file(dest,key,view,METHOD)
                np.save(path,p,allow_pickle=False)
                if not np.array_equal(p,read(path,len(obj.y))):
                    raise ValueError("Readback failed")
                stats.extend(dict(mode=mode,fit=idx,**r) for r in mix.bins(obj,p))
    if driver()!=initial or sources(mix.source_files(root))!=source:
        raise ValueError("Changed development inputs")
    table(dest/"diagnostics.tsv",stats)
    finish(dest,clock,source,initial,rows=len(y),positives=int(y.sum()),**metadata(idx,mode))


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output")
    parser.add_argument("index",type=int,choices=range(len(PAIRS)))
    parser.add_argument("mode",choices=cases.MODES)
    args = parser.parse_args()
    run(base()/args.output,args.index,args.mode)
