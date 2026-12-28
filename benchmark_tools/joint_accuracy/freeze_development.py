"""J017. Refit only the locked D treatment; no U, V, H or natural labels."""
import argparse
from pathlib import Path

import numpy as np
from threadpoolctl import threadpool_limits

import joint_runs as jr
import calibration_fit as codec
from common import read,timed,write
from joint_evidence import base,code,finish,sources,verify
import development_selection as registry
import numeric_trees as tables
import witness_learn as witness
import ancestry_learn as ancestry
import remote_fit as extended


def recipe(candidate):
    stage,mode,policy = (candidate[k] for k in ("stage","mode","policy"))
    if mode not in registry.MODES or stage not in registry.STAGES or policy=="R138":
        raise ValueError("No treatment to fit")
    spec = registry.plan(stage,mode)[policy]
    if (candidate!=dict(stage=stage,mode=mode,policy=policy,**spec)
            or (mode=="phy" and stage=="J010" and spec["method"]!="tree")):
        raise ValueError("Not an admissible registered method")
    name = candidate["method"]
    if stage=="J006":
        return witness.FIELDS[:witness.SETS[name]],witness.gather,witness.data.paths
    if stage=="J010":
        return ancestry.FIELDS[mode][:ancestry.SETS[mode][name]],ancestry.gather,ancestry.data.paths
    f = extended.evidence
    return f.FIELDS[mode][:f.SETS[mode][name]],extended.observe,extended.data.paths


def driver():
    return code(__file__,codec,registry,tables,witness,witness.data,ancestry,
                ancestry.data,extended,extended.evidence,extended.data)


def lock(root,selection,mode):
    if Path(selection).name!=selection:
        raise ValueError("Unexpected source")
    path = root/selection
    seal = verify(path)
    meta = read(path/"choice.json")
    if seal["choice"]!=meta or seal["driver"]!=code(registry,registry.gates,registry.effects,registry.panel):
        raise ValueError("Changed decision or registry")
    if sources([root/name for name in seal["source"]])!=seal["source"]:
        raise ValueError("Changed developmental screening")
    winner = meta[mode]
    if winner["mode"]!=mode:
        raise ValueError("Wrong mode")
    return winner


def refit(path,z,y,w,width):
    with threadpool_limits(limits=1):
        model = ancestry.fit(z,y,w,width)
        data = codec.pack(model)
        tables.validate(data,width)
        np.savez_compressed(path,**data)
        with np.load(path,allow_pickle=False) as f:
            numeric = dict(f)
        for start in range(0,len(z),65536):
            x = z[start:start+65536]
            expected = witness.predict(model,x)
            p = tables.score(numeric,x,width)
            if not np.array_equal(p,expected):
                raise ValueError("Nonidentical model readback")
    return dict(rows=len(z),positive=int(y.sum()),features=width,trees=len(numeric["sizes"]),
                nodes=len(numeric["value"]),equal=True)


def run(dest,selection,mode):
    root = base()
    record = lock(root,selection,mode)
    if record["policy"]=="R138":
        print("No candidate to transfer",mode)
        return
    fields,gather,paths = recipe(record)
    keys = registry.DEV
    inputs = [root/selection]+paths(root,keys)
    before,source = driver(),sources(inputs)
    clock = {}
    dest.mkdir()
    with timed(clock,"load"):
        rows = list(gather(root,keys,mode))
        z,y,w = witness.training(rows,keys)
        if len(fields)!=len(set(fields)):
            raise ValueError("Feature identity changed")
        del rows
    with timed(clock,"fit"):
        checks = refit(dest/"numeric.npz",z,y,w,len(fields))
    with timed(clock,"verify"):
        if (driver()!=before or sources(inputs)!=source or lock(root,selection,mode)!=record):
            raise ValueError("Selection, recipe or inputs changed")
        settings = dict(choice=record,fields=fields,keys=keys,params=witness.PARAMS,
                        target="ortholog" if mode=="phy" and record["stage"]!="J006" else "founder")
        write(dest/"settings.json",settings)
    finish(dest,clock,source,before,selection=selection,mode=mode,checks=checks)


def load(folder,selection,mode):
    root = base()
    seal = verify(folder)
    settings = read(folder/"settings.json")
    choice = lock(root,selection,mode)
    fields,_,paths = recipe(choice)
    if (seal["driver"]!=driver() or seal["selection"]!=selection or seal["mode"]!=mode
            or choice!=settings["choice"] or tuple(settings["keys"])!=registry.DEV
            or settings["params"]!=witness.PARAMS or tuple(settings["fields"])!=fields
            or seal["source"]!=sources([root/selection]+paths(root,registry.DEV))):
        raise ValueError("Different frozen treatment")
    with np.load(folder/"numeric.npz",allow_pickle=False) as f:
        model = dict(f)
    tables.validate(model,len(fields))
    return choice,model,fields


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("output")
    p.add_argument("selection")
    p.add_argument("mode",choices=registry.MODES)
    arg = p.parse_args()
    run(base()/arg.output,arg.selection,arg.mode)
