"""Freeze exactly the independently selected D+U recipe, never a runner-up."""
import argparse

import numpy as np

import mixed_selection as audit
from mixed_selection import cases,risk
from common import read,task_cpus,timed,write
from joint_evidence import base,code,finish,sources,verify
import mixed_fit as calibration


SELECTION = "J024-selection"


def driver():
    return {**audit.driver(),**code(__file__)}


def methods(choice):
    if (choice is None or choice.get("mode") not in cases.MODES or
            choice!=risk.policies(choice["mode"]).get(choice.get("policy")) or not choice["eligible"]):
        raise ValueError("No eligible, registered recipe")
    return risk.METHODS[:2] if choice["method"]=="agreement" else (choice["method"],)


def choice(root,mode):
    chosen = root/SELECTION
    journal = verify(chosen)
    original = read(chosen/"choice.json")
    if (mode not in cases.MODES or set(original)!=set(cases.MODES)
            or journal["choice"]!=original or journal["driver"]!=audit.driver()
            or journal["source"]!=sources(audit.paths(root))):
        raise ValueError("Changed selection")
    record = original[mode]
    methods(record)
    if record["mode"]!=mode or record!=verify(root/f"J024-{mode}")["chosen"]:
        raise ValueError("Inconsistent selection")
    return record


def structure(record):
    mode = record["mode"]
    widths = {k:cases.SETS[mode][k] for k in methods(record)}
    return dict(choice=record,widths=widths,fields=list(cases.FIELDS[mode][:max(widths.values())]),
           train=list(cases.KEYS),params=calibration.fit.witness.PARAMS,
           target="ortholog" if mode=="phy" else "founder")


def paths(root):
    return [root/SELECTION]+calibration.source_files(root)


def run(dest,mode):
    if task_cpus()!=1:
        raise ValueError("Use one CPU for fitting")
    root = base()
    src,initial = sources(paths(root)),driver()
    registered = choice(root,mode)
    schema = structure(registered)
    dest.mkdir()
    clock,checks = {},{}
    with timed(clock,"read"):
        calibration.audit(root)
        z,y,w = calibration.collect(root,cases.KEYS,mode)
    for name,width in schema["widths"].items():
        with timed(clock,name):
            checks[name] = calibration.fit.refit(dest/f"{name}.npz",z,y,w,width)
    write(dest/"settings.json",schema)
    if choice(root,mode)!=registered or sources(paths(root))!=src or initial!=driver():
        raise ValueError("Changed inputs during final fit")
    finish(dest,clock,src,initial,mode=mode,checks=checks,choice=registered)


def load(folder,mode):
    meta = verify(folder)
    registered = choice(base(),mode)
    schema = structure(registered)
    if (read(folder/"settings.json")!=schema or meta["choice"]!=registered or meta["mode"]!=mode
            or meta["driver"]!=driver() or meta["source"]!=sources(paths(base()))):
        raise ValueError("Changed fitted model or input record")
    models = {}
    for name,width in schema["widths"].items():
        with np.load(folder/f"{name}.npz",allow_pickle=False) as f:
            data = dict(f)
        calibration.fit.tables.validate(data,width)
        if meta["checks"][name]["equal"] is not True or meta["checks"][name]["features"]!=width:
            raise ValueError("Numeric comparison missing")
        models[name] = data
    return registered,models,schema["fields"]


if __name__=="__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("output")
    ap.add_argument("mode",choices=cases.MODES)
    args = ap.parse_args()
    run(base()/args.output,args.mode)
