"""J039. Read back every held prediction, including events, and audit errors by origin."""
import argparse

import numpy as np

import relation_lock as lock
from relation_lock import app,cases,fit,project
import mixed_replay as previous
from mixed_replay import changes
from common import task_cpus,timed
from joint_evidence import base,code,finish,sources,verify
from joint_scores import tab
from report import table


def paths(root,mode):
    return project.paths(root,mode)+[root/f"J038-{mode}",root/f"J039-{mode}",root/lock.SELECTION]


def driver():
    return {**lock.driver(),**previous.driver(),**code(__file__)}


def settings(first,second,plan):
    models = {}
    key = app.method(plan)
    for k,folder in (("profile",first),(key,second)):
        with np.load(folder/f"{k}.npz",allow_pickle=False) as data:
            models[k] = dict(data)
    return plan,models,lock.schema(plan)["fields"]


def detail(obs,p,events,plan):
    groups,masks = changes.classes(obs,p,events,plan)
    truth_group = np.where(np.isin(groups["locus"],("ancient","mixed")),"ancestral_family","other")
    # Include family context and error class; a recent paralog can occur
    # in a family with an additional, older duplication.
    for field in ("event","decoy"):
        for kind in np.unique(truth_group):
            keep = truth_group==kind
            for level in np.unique(groups[field][keep]):
                selected = keep&(groups[field]==level)
                counts = changes.counts(masks,selected)
                if any(counts[k] for k in changes.CATEGORIES[:4]):
                    yield dict(mode=obs.design.mode,key=obs.design.key,view=obs.design.view,
                         family=kind,by=field,level=level,**counts)


def run(dest,mode):
    if task_cpus()!=1:
        raise ValueError("One CPU for selected decision replay")
    root = base()
    initial,source = driver(),sources(paths(root,mode))
    plan = lock.decision(root,mode)
    selected = plan["policy"]
    projection = root/f"J038-{mode}"
    project.check(projection,root,mode)
    records = changes.registry.unique([r for r in tab(root/f"J039-{mode}/R138_histories.tsv")
                                    if r["policy"]==selected],("key","view"))
    first,second = project.verify_scores(root,mode)
    clock,entries,changes_by,context = {},[],[],[]
    dest.mkdir()
    for k in cases.KEYS:
        with timed(clock,k):
            models = settings(first[k],second[k],plan)
            for obs in cases.observed(root,k,mode):
                d = obs.design
                data,stats = app.evaluate(d,models)
                scores = fit.scores(root,first,second,d)
                p = project.method_scores(scores,plan["method"],len(d.called))
                with np.load(projection/f"{k}-{d.view}.npz",allow_pickle=False) as f:
                    i, = np.flatnonzero(f["names"]==selected)
                    expected = f["groups"][i],f["events"][i]
                previous.same(d,data,expected,p)
                ref = records.pop((k,d.view))
                actual = previous.assess.compare(obs,data)
                changes.registry.exact(ref,{c:v for c,v in actual.items() if c in ref})
                changes_by.extend(changes.one(obs,p,expected[1],plan,ref))
                context.extend(detail(obs,p,expected[1],plan))
                entries.append(dict(key=k,mode=mode,view=d.view,policy=selected,
                    interactions=len(p),added=len(data["added"]),dropped=len(data["dropped"]),**stats))
    if records or len(entries)!=len(lock.choice.audit.WINDOWS) or sources(paths(root,mode))!=source or driver()!=initial:
        raise ValueError("Changed or incomplete analysis")
    table(dest/"replay.tsv",entries)
    table(dest/"context.tsv",context)
    table(dest/"changes.tsv",changes.aggregate(changes_by))
    table(dest/"histories.tsv",changes_by)
    finish(dest,clock,source,initial,choice=plan)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output")
    parser.add_argument("mode",choices=cases.MODES)
    args = parser.parse_args()
    run(base()/args.output,args.mode)
