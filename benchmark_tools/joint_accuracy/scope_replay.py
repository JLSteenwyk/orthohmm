"""J047. Verify the designated pair of decisions using only deployment interfaces."""
import argparse

import numpy as np

import scope_choice as selection
import scope_apply as app
from scope_choice import study,fit,cases,reg,review
from scope_project import ex
from common import read,timed,task_cpus
from joint_evidence import base,code,finish,sources,verify
from joint_scores import tab
from report import table


HERE = ex.lock.HERE


def driver():
    return {**selection.driver(),**app.driver(),**code(__file__)}


def decision(root,mode):
    folder = root/selection.SELECTION
    res = verify(folder)
    choice = read(folder/"choice.json")
    previous = root/f"J047-{mode}"
    meta = verify(previous)
    if (mode not in cases.MODES or set(choice)!=set(cases.MODES) or res["choice"]!=choice
            or res["driver"]!=selection.driver() or res["source"]!=sources(selection.paths(root))
            or read(HERE/"J047_choice.json")!=choice or meta["driver"]!=review.driver()
            or meta["source"]!=sources(review.paths(root,mode)) or meta["chosen"]!=choice[mode]
            or choice[mode] is None or choice[mode]!=app.gate.policies(mode).get(choice[mode]["policy"])):
        raise ValueError("Not the nominated decision")
    return choice[mode]


def paths(root,mode):
    return [*review.paths(root,mode),root/f"J047-{mode}",root/selection.SELECTION]


def table_model(folder,choice):
    if choice["model"] is None:
        return None
    with np.load(folder/(choice["model"]+".npz"),allow_pickle=False) as stored:
        model = dict(stored)
    fit.tables.validate(model,len(app.gate.evidence.FIELDS[choice["mode"]]))
    return model


def run(mode):
    if task_cpus()!=1:
        raise ValueError("Require one CPU")
    root = base()
    src,initial = sources(paths(root,mode)),driver()
    plan = decision(root,mode)
    name = plan["policy"]
    prior = ex.lock.decision(root,mode)
    projection = study.audit(root,mode)
    route = study.routing(root,mode)
    dest = root/f"J047-replay-{mode}"
    dest.mkdir()
    clock,stats = {},[]
    old = reg.unique((r for r in tab(root/f"J047-{mode}/R138_histories.tsv") if r["policy"]==name),
                     ("key","view"))
    before,second = ex.project.verify_scores(root,mode)
    for key in cases.KEYS:
        with timed(clock,key):
            pair,_,folder = route[key]
            settings = plan,ex.selected.settings(*pair,prior),table_model(folder,plan)
            for obs in cases.observed(root,key,mode):
                d = obs.design
                data,summary = app.evaluate(d,settings)
                fitted = ex.selected.fit.scores(root,before,second,d)
                p = ex.project.method_scores(fitted,prior["method"],len(d.called))
                with np.load(ex.filename(projection,key,d.view),allow_pickle=False) as f:
                    i, = np.flatnonzero(f["names"]==name)
                    original = f["groups"][i],f["events"][i]
                    if summary["edits"]!=int(f["accept"][i].sum()) or summary["initial"]!=len(f["blocks"]):
                        raise ValueError("Decision count changed")
                ex.selected.previous.same(d,data,original,p)
                reference = old.pop((key,d.view))
                check = ex.selected.previous.assess.compare(obs,data)
                reg.exact(reference,{k:v for k,v in check.items() if k in reference})
                stats.append(dict(key=key,mode=mode,view=d.view,policy=name,links=len(p),
                             added=len(data["added"]),removed=len(data["dropped"]),**summary))
    if old or len(stats)!=40 or src!=sources(paths(root,mode)) or initial!=driver():
        raise ValueError("Incomplete replay or changed sources")
    table(dest/"replay.tsv",stats)
    finish(dest,clock,src,initial,choice=plan,proposal=prior)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode",choices=cases.MODES)
    run(parser.parse_args().mode)
