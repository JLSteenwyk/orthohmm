"""J042/J043. Generate interventions without either the outer or the example history."""
import argparse

from threadpoolctl import threadpool_limits

import relation_replay as selected
from relation_replay import fit,lock,cases
from relationship_fit import mix,nest
from common import task_cpus,timed
from joint_evidence import base,code,finish,sources,verify
from report import table


def driver():
    return {**selected.driver(),**code(__file__)}


def single(idx):
    others,learn = mix.partition(idx)
    return learn,others


def route(idx):
    train,test = nest.partition(idx)
    left,right = [j for j in range(4) if j not in nest.PAIRS[idx]]
    index = {}
    for learner,example in ((left,right),(right,left)):
        seen,held = single(learner)
        target = single(example)[0]
        if (not set(target)<=set(held) or set(seen)&set(test+target)
                or set(target+seen)!=set(train)):
            raise ValueError("Outer or focal history used for training")
        index.update(dict.fromkeys(target,learner))
    if len(index)!=8 or set(index)!=set(train):
        raise ValueError("Missing inner assignment")
    return index


def paths(root,stage,idx,mode):
    data = mix.source_files(root)
    if stage=="J042":
        return data
    if stage!="J043":
        raise ValueError("Unknown inner stage")
    return [*data,root/lock.SELECTION,root/f"J039-{mode}",root/f"J036-{mode}-{idx}",
            *[root/f"J042-{mode}-{j}" for j in sorted(set(route(idx).values()))]]


def settings(root,stage,idx,mode):
    if stage=="J042":
        train,held = single(idx)
        method = "profile"
        width = cases.SETS[mode][method]
        index,plan = {},None
    elif stage=="J043":
        train,held = nest.partition(idx)
        plan = lock.decision(root,mode)
        method = selected.app.method(plan)
        width = fit.rel.SETS[mode][method]
        index = route(idx)
    else:
        raise ValueError("Unknown stage")
    return dict(stage=stage,index=idx,mode=mode,choice=plan,method=method,width=width,
       route=index,train=list(train),held=list(held),params=fit.fit.witness.PARAMS)


def folder(root,stage,idx,mode):
    return root/f"{stage}-{mode}-{idx}"


def confirm(root,stage,idx,mode):
    path = folder(root,stage,idx,mode)
    seal = verify(path)
    if (seal["driver"]!=driver() or seal["source"]!=sources(paths(root,stage,idx,mode))
            or seal["settings"]!=settings(root,stage,idx,mode)):
        raise ValueError("Changed nested estimates")
    return path


def previous(root,idx,mode):
    data = folder(root,"J036",idx,mode)
    m = verify(data)
    if (m["driver"]!=nest.driver() or m["source"]!=sources(mix.source_files(root))
            or any(m[k]!=v for k,v in nest.metadata(idx,mode).items())):
        raise ValueError("Changed two-fold exclusion")
    return data


def samples(root,recipe):
    stage,idx,mode = (recipe[k] for k in ("stage","index","mode"))
    train,held = recipe["train"],recipe["held"]
    if stage=="J042":
        z,y,w = mix.collect(root,train,mode)
        examples = [mix.example(root,k,v,mode) for k in held for v in cases.views(k)]
    else:
        route_map = recipe["route"]
        paths = {i:confirm(root,"J042",i,mode) for i in set(route_map.values())}
        origin = {k:paths[j] for k,j in route_map.items()}
        other = dict.fromkeys(held,previous(root,idx,mode))
        z,y,w = fit.collection(root,origin,train,mode)
        examples = [fit.example(root,other,k,v,mode) for k in held for v in cases.views(k)]
    if {r.key for r in examples}&set(train) or len(examples)!=5*len(held)//2:
        raise ValueError("Wrong held samples")
    return z,y,w,examples


def run(stage,idx,mode):
    if task_cpus()!=1 or mode not in cases.MODES:
        raise ValueError("One thread required")
    root = base()
    dest = folder(root,stage,idx,mode)
    spec = settings(root,stage,idx,mode)
    data = paths(root,stage,idx,mode)
    initial,source = driver(),sources(data)
    clock = {}
    dest.mkdir()
    with timed(clock,"audit"):
        mix.audit(root)
    with timed(clock,"input"):
        z,y,w,held = samples(root,spec)
    with timed(clock,"fit"),threadpool_limits(limits=1):
        model = fit.fit.ancestry.fit(z,y,w,spec["width"])
        stats = fit.predict(dest,mode,idx,spec["method"],spec["width"],model,held)
    if source!=sources(data) or initial!=driver():
        raise ValueError("Changed calibration input")
    table(dest/"diagnostics.tsv",stats)
    finish(dest,clock,source,initial,settings=spec,rows=len(y),positives=int(y.sum()))


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage",choices=("J042","J043"))
    parser.add_argument("index",type=int)
    parser.add_argument("mode",choices=cases.MODES)
    args = parser.parse_args()
    run(args.stage,args.index,args.mode)
