"""J050. Record conditional stability before reading any outcome of interest."""
import argparse
from collections import defaultdict

import numpy as np

import structural_stability as test
import scope_replay as replay
from scope_replay import ex,study,cases,reg
from common import task_cpus,timed
from joint_evidence import base,code,finish,sources
from joint_scores import tab
from report import table


SUMMARY = ("direction","structure","overlap","omit","concur","joint")
EVENTS = ("locus","event","decoy")
COUNT = ("scopes","clean","clean_gains","clean_removals",*ex.ACTIONS)


def driver():
    return {**replay.driver(),**code(__file__,test)}


def paths(root,mode):
    return [*replay.paths(root,mode),root/f"J047-replay-{mode}"]


def read(root,k,v,m,choice):
    with np.load(ex.filename(root/f"J046-{m}",k,v),allow_pickle=False) as data:
        i, = np.flatnonzero(data["names"]==choice["policy"])
        return data["blocks"],data["accept"][i],data["events"][i]


def measure(root,d,choice,plan,folders):
    blocks,scores,alt,ev = ex.ballot(d,folders,plan)
    ex.original(root,d,plan,alt)
    original,accepted,_ = read(root,d.key,d.view,d.mode,choice)
    if not np.array_equal(ev.blocks,original):
        raise ValueError("Different held scope")
    q = ex.project.method_scores(scores,plan["method"],len(d.called))
    def affinity(p):
        return test.opt.affinity(p,d.called,plan["t"],plan["b"])
    weights = dict(proposal=affinity(q),profile=affinity(scores["profile"]),
                second=affinity(scores[ex.selected.app.method(plan)]))
    out = []
    for j,keep,n in zip(original,accepted,ev.counts,strict=True):
        data = test.evaluate(d,blocks[j],alt,weights)
        out.append(dict(block=int(j),edits=int(n),retained=int(keep),**data,
                        joint=data["omit"]+"_"+data["concur"]))
    return out


def verify_counts(movements,src,name):
    if tuple(sum(row[k] for row in movements) for k in ex.ACTIONS)!=tuple(int(src[k]) for k in ex.ACTIONS):
        raise ValueError("Incomplete "+name)


def prepare(root,mode,choice,plan,route):
    return {(k,v):measure(root,cases.design(root,k,v,mode),choice,plan,route[k][0])
            for k in cases.KEYS for v in cases.views(k)}


def roles(obs,alt,retained,counts):
    d = obs.design
    truth = ex.changes.member(d.code(),obs.truth)
    change = (alt!=-2)&((alt>=0)!=d.called)
    add,drop = change&~d.called,change&d.called
    masks = (add&truth,add&~truth,drop&truth,drop&~truth)
    classes,_ = ex.changes.classes(obs,np.zeros(len(change)),alt,dict(t=.5,b=0.))
    for by in EVENTS:
        for use in (0,1):
            subset = change&((retained!=-2)==use)
            for name in np.unique(classes[by][subset]):
                use_mask = subset&(classes[by]==name)
                index = (d.mode,d.key[0],use,by,name)
                counts[index]+=np.array([int((use_mask&t).sum()) for t in masks])


def outcomes(root,mode,choice,plan,route,data):
    events = defaultdict(lambda:np.zeros(4,np.int64))
    output = []
    held = reg.unique((r for r in tab(root/f"J047-{mode}/R138_histories.tsv")
        if r["policy"] in (choice["policy"],plan["policy"])),("key","view","policy"))
    for k in cases.KEYS:
        for obs in cases.observed(root,k,mode):
            d = obs.design
            folder = route[k][1]
            ev,_,original = ex.sample(folder,k,d.view,mode)
            _,accepted,modified = read(root,k,d.view,mode,choice)
            roles(obs,original,modified,events)
            labels = np.load(folder/f"{k}-{d.view}-counts.npy",allow_pickle=False)
            clean = ex.clean(labels)
            group = []
            for row,counts,is_clean,j,keep in zip(data.pop((k,d.view)),labels,clean,ev.blocks,accepted,strict=True):
                if row["block"]!=j or row["retained"]!=keep or row["edits"]!=counts.sum():
                    raise ValueError("Order or coverage changed")
                group.append(dict(mode=mode,key=k,panel=k[0],view=d.view,**row,
                   scopes=1,clean=int(is_clean),clean_gains=int(counts[0])*int(is_clean),
                   clean_removals=int(counts[3])*int(is_clean),**dict(zip(ex.ACTIONS,counts.tolist()))))
            verify_counts(group,held.pop((k,d.view,plan["policy"])),"nomination")
            verify_counts([r for r in group if r["retained"]],held.pop((k,d.view,choice["policy"])),"selection")
            output.extend(group)
    if held or data:
        raise ValueError("Missing matched outcomes")
    audit = [dict(mode=m,panel=p,retained=v,by=by,level=key,**dict(zip(ex.ACTIONS,counts.tolist())))
              for (m,p,v,by,key),counts in sorted(events.items())]
    return output,audit


def summarize(rows,events):
    aggregate = defaultdict(lambda:dict.fromkeys(COUNT,0))
    for r in rows:
        for name in SUMMARY:
            key = (r["mode"],r["panel"],r["retained"],name,r[name])
            for k in COUNT:
                aggregate[key][k]+=r[k]
    result = [dict(mode=m,panel=p,retained=g,by=b,level=l,**metrics)
              for (m,p,g,b,l),metrics in sorted(aggregate.items())]
    for panel in ("D","U"):
        for retained in (0,1):
            reference = {k:sum(r[k] for r in rows if r["panel"]==panel and r["retained"]==retained)
                         for k in COUNT}
            for table_,fields in ((result,SUMMARY),(events,EVENTS)):
                for name in fields:
                    reduced = [x for x in table_ if x["panel"]==panel and x["retained"]==retained and x["by"]==name]
                    verify_counts(reduced,reference,name)
    return result


def run(mode):
    if task_cpus()!=1:
        raise ValueError("One CPU per mode")
    root = base()
    files = paths(root,mode)
    src,initial = sources(files),driver()
    choice = replay.decision(root,mode)
    plan = ex.lock.decision(root,mode)
    proof = replay.verify(files[-1])
    if (proof["source"]!=sources(files[:-1]) or proof["driver"]!=replay.driver()
            or proof["choice"]!=choice or proof["proposal"]!=plan):
        raise ValueError("Different nominations")
    dest = root/f"J050-{mode}"
    dest.mkdir()
    clock = {}
    with timed(clock,"observed"):
        route = study.routing(root,mode)
        data = prepare(root,mode,choice,plan,route)
        table(dest/"evidence.tsv",[dict(key=k,view=v,**r) for (k,v),group in data.items() for r in group])
    with timed(clock,"readback"):
        rows,events = outcomes(root,mode,choice,plan,route,data)
        summary = summarize(rows,events)
        for name,items in (("detail",rows),("events",events),("summary",summary)):
            table(dest/f"{name}.tsv",items)
    if driver()!=initial or sources(files)!=src:
        raise ValueError("Changed diagnosis")
    finish(dest,clock,src,initial,mode=mode,choice=choice,proposal=plan)


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("mode",choices=cases.MODES)
    run(p.parse_args().mode)
