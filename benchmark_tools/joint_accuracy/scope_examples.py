"""J044: build scope decisions in a separate pass from labeling the observed edits."""
import argparse
from dataclasses import asdict

import numpy as np

import risk_inner as inner
import scope_evidence as evidence
from risk_inner import selected,lock,mix,nest,cases
from relation_replay import project,changes
from common import timed,task_cpus
from joint_evidence import base,code,finish,sources,verify
from joint_scores import tab
from report import table


ACTIONS = ("added_tp","added_fp","lost_tp","removed_fp")


def paths(root,idx,mode):
    ids = sorted(set(nest.routing(idx).values()))
    return [*selected.paths(root,mode),root/f"J039-replay-{mode}",
            *[inner.folder(root,s,j,mode) for s in ("J042","J043")
              for j in (range(4) if s=="J042" else ids)]]


def driver():
    return {**inner.driver(),**code(__file__,evidence,evidence.check)}


def settings(root,idx,mode):
    train,test = mix.partition(idx)
    return dict(choice=lock.decision(root,mode),mode=mode,fold=idx,train=list(train),held=list(test),
                route=nest.routing(idx),fields=list(evidence.FIELDS[mode]))


def check(root,idx,mode):
    path = inner.folder(root,"J044",idx,mode)
    m = verify(path)
    if (m["source"]!=sources(paths(root,idx,mode)) or m["driver"]!=driver()
            or m["settings"]!=settings(root,idx,mode)):
        raise ValueError("Changed training or validation examples")
    return path


def routing(root,idx,mode):
    proof = verify(root/f"J039-replay-{mode}")
    if (proof["driver"]!=selected.driver() or proof["choice"]!=lock.decision(root,mode)
            or proof["source"]!=sources(selected.paths(root,mode))):
        raise ValueError("Incomplete prior validation")
    project.check(root/f"J038-{mode}",root,mode)
    first,second = project.verify_scores(root,mode)
    for j in range(4):
        inner.confirm(root,"J042",j,mode)
    route = nest.routing(idx)
    paths = {j:(inner.previous(root,j,mode),inner.confirm(root,"J043",j,mode)) for j in set(route.values())}
    return {k:paths[route[k]] if k in route else (first[k],second[k]) for k in cases.KEYS}


def filename(dest,key,view):
    return dest/f"{key}-{view}.npz"


def ballot(d,folders,plan):
    method = selected.app.method(plan)
    def prediction(folder,name):
        return nest.read(mix.score_file(folder,d.key,d.view,name),len(d.called))
    p,q = prediction(folders[0],"profile"),prediction(folders[1],method)
    blocks = project.assignment.prepare(d,"linked")
    scores = {"profile":p,method:q}
    alt = project.project(d,blocks,scores,plan)[0]
    return blocks,scores,alt,evidence.collect(d,blocks,alt,p,q)


def original(root,d,plan,alt):
    with np.load(filename(root/f"J038-{d.mode}",d.key,d.view),allow_pickle=False) as source:
        i, = np.flatnonzero(source["names"]==plan["policy"])
        if not np.array_equal(alt.group,source["groups"][i]) or not np.array_equal(alt.events,source["events"][i]):
            raise ValueError("Different held scope proposal")


def prepare(root,dest,meta,paths):
    mode,plan = meta["mode"],meta["choice"]
    for key in cases.KEYS:
        for view in cases.views(key):
            d = cases.design(root,key,view,mode)
            _,_,alt,ev = ballot(d,paths[key],plan)
            if key in meta["held"]:
                original(root,d,plan,alt)
            np.savez_compressed(filename(dest,key,view),events=alt.events,groups=alt.group,**asdict(ev))


def sample(dest,key,view,mode):
    with np.load(filename(dest,key,view),allow_pickle=False) as data:
        ev = evidence.Evidence(**{k:data[k] for k in ("features","blocks","counts","unopposed","consensus")})
        return ev.validate(mode),data["groups"],data["events"]


def outcome(d,blocks,ev,events,truth):
    if truth.dtype!=bool or truth.shape!=d.called.shape:
        raise ValueError("Wrong truth")
    swap = (events!=-2)&((events>=0)!=d.called)
    add,drop = swap&~d.called,swap&d.called
    masks = np.stack((add&truth,add&~truth,drop&truth,drop&~truth))
    cells = np.array([masks[:,blocks[j].index].sum(1) for j in ev.blocks],dtype=np.int64).reshape(-1,4)
    if not np.array_equal(cells.sum(1),ev.counts) or not np.array_equal(cells.sum(0),masks.sum(1)):
        raise ValueError("Lost or duplicate changes")
    return cells


def clean(cells):
    if cells.ndim!=2 or cells.shape[1]!=4 or cells.dtype.kind!="i" or (cells<0).any() or (cells.sum(1)==0).any():
        raise ValueError("Invalid outcomes")
    return (cells[:,1]==0)&(cells[:,2]==0)


def label(root,dest,meta):
    mode,nominated = meta["mode"],meta["choice"]["policy"]
    expected = {(r["key"],r["view"]):r for r in tab(root/f"J039-{mode}/R138_histories.tsv")
                if r["policy"]==nominated and r["key"] in meta["held"]}
    if len(expected)!=10:
        raise ValueError("Missing nominated outcomes")
    for key in cases.KEYS:
        test = key in meta["held"]
        for obs in cases.observed(root,key,mode):
            d = obs.design
            ev,g,e = sample(dest,key,d.view,mode)
            blocks = project.assignment.prepare(d,"linked")
            if evidence.check.verify(d,blocks,g,e)!=len(ev.blocks):
                raise ValueError("Changed events")
            cells = outcome(d,blocks,ev,e,changes.member(d.code(),obs.truth))
            sums = dict(zip(ACTIONS,cells.sum(0).tolist()))
            if test:
                ref = expected.pop((key,d.view))
                if any(sums[k]!=int(ref[k]) for k in ACTIONS):
                    raise ValueError("Inconsistent held outcomes")
            np.save(dest/f"{key}-{d.view}-counts.npy",cells,allow_pickle=False)
            yield dict(fold=meta["fold"],mode=mode,key=key,view=d.view,held=test,
                       proposals=len(cells),clean=int(clean(cells).sum()),**sums)
    if expected:
        raise ValueError("Incomplete coverage")


def main(idx,mode):
    if task_cpus()!=1:
        raise ValueError("One CPU per split")
    root = base()
    dest = inner.folder(root,"J044",idx,mode)
    data = paths(root,idx,mode)
    src,initial,meta = sources(data),driver(),settings(root,idx,mode)
    dest.mkdir()
    clock = {}
    with timed(clock,"audit"):
        route = routing(root,idx,mode)
    with timed(clock,"evidence"):
        prepare(root,dest,meta,route)
    with timed(clock,"evaluate"):
        records = list(label(root,dest,meta))
    if len(records)!=40 or src!=sources(data) or initial!=driver():
        raise ValueError("Missing history or changed dependencies")
    table(dest/"examples.tsv",records)
    finish(dest,clock,src,initial,settings=meta)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("fold",type=int,choices=range(4))
    parser.add_argument("mode",choices=cases.MODES)
    args = parser.parse_args()
    main(args.fold,args.mode)
