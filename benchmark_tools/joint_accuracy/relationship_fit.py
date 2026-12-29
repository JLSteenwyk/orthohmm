"""J037. Nested relationship and combined fits on development only."""
import argparse
from dataclasses import replace

import numpy as np
from threadpoolctl import threadpool_limits

import nested_fit as nest
from nested_fit import cases,fit,mix
import relationship_support as rel
from common import task_cpus,timed
from joint_evidence import base,code,finish,sources,verify
from report import table


def driver():
    return {**nest.driver(),**code(__file__,rel,rel.logic,rel.profile.assignment)}


def paths(root,idx,mode):
    return mix.paths(root,mode)+nest.route_paths(root,idx,mode)


def metadata(idx,mode):
    train,test = mix.partition(idx)
    return dict(mode=mode,fold=idx,train=list(train),test=list(test),route=nest.routing(idx),
                fields=list(rel.FIELDS[mode]),sets=rel.SETS[mode],params=fit.witness.PARAMS,
                target="founder" if mode=="seq" else "ortholog")


def inputs(d,raw,p):
    if (not np.array_equal(d.called,raw.called) or
            (raw.key,raw.view)!=(d.key,d.view) or
            not np.array_equal(d.z,raw.z[:,:d.z.shape[1]])):
        raise ValueError("Changed context")
    blocks = rel.profile.assignment.prepare(d,"linked")
    taxa = int(d.sp.max())+1
    z = rel.evidence(d.mode,taxa,d.sp,blocks,d.called,d.guide,raw.z,p,check=True)
    if not np.array_equal(z[:,rel.SETS[d.mode]["relational"]:],raw.z):
        raise ValueError("Lost original evidence")
    return replace(raw,z=z)


def example(root,folders,key,view,mode):
    d = cases.design(root,key,view,mode)
    raw = mix.example(root,key,view,mode)
    with np.load(cases.file(root/f"J021-{key}",view,mode),allow_pickle=False) as f:
        if not np.array_equal(f["codes"],d.code()):
            raise ValueError("Interaction order changed")
    p = nest.read(mix.score_file(folders[key],key,view,nest.METHOD),len(d.called))
    return inputs(d,raw,p)


def collection(root,folders,train,mode):
    if set(folders)!=set(train):
        raise ValueError("Invalid relationship training split")
    return mix.training([example(root,folders,k,v,mode) for k in train for v in cases.views(k)],train)


def predict(dest,mode,idx,name,width,model,items):
    numbers = fit.codec.pack(model)
    fit.tables.validate(numbers,width)
    np.savez_compressed(dest/f"{name}.npz",**numbers)
    with np.load(dest/f"{name}.npz",allow_pickle=False) as f:
        reread = dict(f)
    results = []
    for item in items:
        p = fit.witness.predict(model,item.z)
        if not np.array_equal(p,fit.tables.score(reread,item.z,width)):
            raise ValueError("Numeric relationship model disagrees")
        path = mix.score_file(dest,item.key,item.view,name)
        np.save(path,p,allow_pickle=False)
        if not np.array_equal(p,nest.read(path,len(item.y))):
            raise ValueError("Reread failed")
        results.extend(dict(mode=mode,fold=idx,method=name,**r) for r in mix.bins(item,p))
    return results


def run(dest,idx,mode):
    if task_cpus()!=1 or mode not in cases.MODES:
        raise ValueError("One CPU required per split")
    root = base()
    initial,source = driver(),sources(paths(root,idx,mode))
    train,test = mix.partition(idx)
    clock,stats = {},[]
    dest.mkdir()
    with timed(clock,"audit"):
        mix.audit(root)
        a,b = nest.folders(root,idx,mode)
    with timed(clock,"read"):
        z,y,w = collection(root,a,train,mode)
        held = [example(root,b,k,v,mode) for k in test for v in cases.views(k)]
    with threadpool_limits(limits=1):
        for name,width in rel.SETS[mode].items():
            with timed(clock,name):
                model = fit.ancestry.fit(z,y,w,width)
                stats.extend(predict(dest,mode,idx,name,width,model,held))
    if driver()!=initial or sources(paths(root,idx,mode))!=source:
        raise ValueError("Sources changed")
    table(dest/"diagnostics.tsv",stats)
    finish(dest,clock,source,initial,rows=len(y),positives=int(y.sum()),**metadata(idx,mode))


def folds(root,mode):
    held = {}
    for i in range(4):
        path = root/f"J037-{mode}-{i}"
        actual = verify(path)
        if (actual["driver"]!=driver() or actual["source"]!=sources(paths(root,i,mode))
                or any(actual[k]!=v for k,v in metadata(i,mode).items())):
            raise ValueError("Incorrect relationship model")
        for k in mix.partition(i)[1]:
            if k in held:
                raise ValueError("History scored twice")
            held[k] = path
    if set(held)!=set(cases.KEYS):
        raise ValueError("Incomplete predictions")
    return held


def scores(root,before,held,d):
    p = mix.scores(root,before,d)[nest.METHOD]
    new = {name:nest.read(mix.score_file(held[d.key],d.key,d.view,name),len(p))
           for name in rel.SETS[d.mode]}
    return dict(profile=p,**new)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output")
    parser.add_argument("outer",type=int,choices=range(4))
    parser.add_argument("mode",choices=cases.MODES)
    args = parser.parse_args()
    run(base()/args.output,args.outer,args.mode)
