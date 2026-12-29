"""Refit only a nominated, independently replayed scope rule for transfer."""
import argparse

from threadpoolctl import threadpool_limits

import scope_replay as replay
from scope_replay import ex,fit,app,cases
from common import task_cpus,timed,write,read
from joint_evidence import base,code,finish,sources,verify


def driver():
    return {**replay.driver(),**code(__file__)}


def pinned(root,mode):
    return [root/f"J047-replay-{mode}",root/f"J039-lock-{mode}",root/f"J024-lock-{mode}",
            root/f"J039-replay-{mode}"]


def schema(root,mode):
    plan = replay.decision(root,mode)
    first = ex.lock.decision(root,mode)
    receipt = verify(pinned(root,mode)[0])
    if (receipt["choice"]!=plan or receipt["proposal"]!=first or receipt["driver"]!=replay.driver()
            or receipt["source"]!=sources(replay.paths(root,mode))):
        raise ValueError("Incomplete or changed replay")
    return dict(plan=plan,proposal=first,contexts=list(cases.KEYS),
                columns=list(app.gate.evidence.FIELDS[mode]),params=fit.PARAMS if plan["model"] else None)


def paths(root,mode):
    return [*replay.paths(root,mode),*pinned(root,mode)[:3]]


def training_set(root,mode):
    groups = {}
    for h in range(4):
        folder = ex.check(root,h,mode)
        for key in fit.mix.partition(h)[1]:
            if key in groups:
                raise ValueError("Repeated held example")
            groups[key] = folder
    if set(groups)!=set(cases.KEYS):
        raise ValueError("Missing held cases")
    return [fit.example(groups[key],key,v,mode) for key in cases.KEYS for v in cases.views(key)]


def run(mode):
    if task_cpus()!=1:
        raise ValueError("One CPU for refit")
    root = base()
    src,initial = sources(paths(root,mode)),driver()
    settings = schema(root,mode)
    plan = settings["plan"]
    dest = root/f"J047-lock-{mode}"
    dest.mkdir()
    clock,stats = {},{}
    with timed(clock,"audit"):
        if ex.lock.load(root,mode)[0]!=settings["proposal"]:
            raise ValueError("Changed upstream proposal")
    if plan["model"]:
        with timed(clock,"load"):
            data = training_set(root,mode)
        with timed(clock,"fit"),threadpool_limits(limits=1):
            model,numeric,stats = fit.learn(dest,mode,plan["model"],data,cases.KEYS)
            if sum(len(fit.predict(r,model,numeric)) for r in data)!=stats["n"]:
                raise ValueError("Incomplete portable refit")
    if initial!=driver() or src!=sources(paths(root,mode)) or settings!=schema(root,mode):
        raise ValueError("Changed refit dependencies")
    write(dest/"settings.json",settings)
    finish(dest,clock,src,initial,choice=plan,fit=stats)


def load(root,mode):
    folder = root/f"J047-lock-{mode}"
    settings = schema(root,mode)
    plan = settings["plan"]
    proof = verify(folder)
    if (proof["driver"]!=driver() or proof["choice"]!=plan or read(folder/"settings.json")!=settings
            or proof["source"]!=sources(paths(root,mode)) or bool(plan["model"])!=bool(proof["fit"])):
        raise ValueError("Invalid selected model")
    prior = ex.lock.load(root,mode)
    if prior[0]!=settings["proposal"]:
        raise ValueError("Changed source model")
    return (plan,prior,replay.table_model(folder,plan)),[folder,*pinned(root,mode)]


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("mode",choices=cases.MODES)
    run(p.parse_args().mode)
