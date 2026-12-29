"""J039. Audit one decision, then fit the second stage only on J022 held predictions."""
import argparse
from pathlib import Path
import numpy as np

import relationship_choice as choice
import relation_apply as app
from relationship_review import frozen,cases,fit,project
from common import read,task_cpus,timed,write
from joint_evidence import base,code,finish,sources,verify


SELECTION = "J039-selection"
HERE = Path(__file__).resolve().parent


def driver():
    return {**choice.driver(),**app.driver(),**code(__file__)}


def decision(root,mode):
    folder = root/SELECTION
    seal = verify(folder)
    selection = read(folder/"choice.json")
    if (mode not in cases.MODES or set(selection)!=set(cases.MODES) or selection!=seal["choice"]
            or seal["driver"]!=choice.driver() or seal["source"]!=sources(choice.paths(root))
            or selection[mode]!=verify(root/f"J039-{mode}")["chosen"]):
        raise ValueError("Changed development choice")
    record = selection[mode]
    if app.method(record)=="profile" or record["mode"]!=mode:
        raise ValueError("Not a selected two-stage method")
    return record


def schema(plan):
    key = app.method(plan)
    mode = plan["mode"]
    width = app.rel.SETS[mode][key]
    return dict(record=plan,stage=key,fields=list(app.rel.FIELDS[mode][:width]),
                params=fit.fit.witness.PARAMS,train=list(cases.KEYS),
                target="founder" if mode=="seq" else "ortholog")


def paths(root,mode):
    return fit.mix.paths(root,mode)+[root/SELECTION,root/f"J024-lock-{mode}",root/f"J039-replay-{mode}"]


def core(root,mode):
    primary,tables,fields = frozen.load(root/f"J024-lock-{mode}",mode)
    if (primary["policy"]!=project.CONTROL or tuple(fields)!=cases.FIELDS[mode]
            or set(tables)!={"profile"}):
        raise ValueError("Changed first stage")
    return tables["profile"]


def run(dest,mode):
    root = base()
    initial,source = driver(),sources(paths(root,mode))
    plan = decision(root,mode)
    data = schema(plan)
    if (task_cpus()!=1 or plan!=read(HERE/"J039_choice.json")[mode] or
            verify(root/f"J039-replay-{mode}")["choice"]!=plan):
        raise ValueError("Review and replay required")
    clock = {}
    dest.mkdir()
    with timed(clock,"audit"):
        fit.mix.audit(root)
        core(root,mode)
        held = fit.mix.folds(root,mode)
    with timed(clock,"train_input"):
        z,y,w = fit.collection(root,held,cases.KEYS,mode)
    with timed(clock,"refit"):
        checks = fit.fit.refit(dest/"second.npz",z,y,w,len(data["fields"]))
    write(dest/"settings.json",data)
    if initial!=driver() or sources(paths(root,mode))!=source or decision(root,mode)!=plan:
        raise ValueError("Inputs changed")
    finish(dest,clock,source,initial,checks=checks,choice=plan)


def load(root,mode):
    folder = root/f"J039-lock-{mode}"
    seal = verify(folder)
    plan = decision(root,mode)
    data = schema(plan)
    fields = data["fields"]
    if (seal["driver"]!=driver() or seal["source"]!=sources(paths(root,mode))
            or read(folder/"settings.json")!=data or seal["choice"]!=plan
            or seal["checks"]["equal"] is not True or seal["checks"]["features"]!=len(fields)):
        raise ValueError("Refit invalid")
    with np.load(folder/"second.npz",allow_pickle=False) as file:
        values = dict(file)
    fit.fit.tables.validate(values,len(fields))
    return plan,{"profile":core(root,mode),data["stage"]:values},fields


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output")
    parser.add_argument("mode",choices=cases.MODES)
    args = parser.parse_args()
    run(base()/args.output,args.mode)
