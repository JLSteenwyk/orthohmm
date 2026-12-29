"""Conditional J018/J019 simulation driver with verification before generation."""
import argparse
from importlib.metadata import version
import os
from pathlib import Path
import shutil
from tempfile import TemporaryDirectory

import numpy as np

import joint_runs as jr
from common import REC,SPEED,digest,read,task_cpus,timed,write
from joint_evidence import base,code,finish,sources,verify
from report import table
import transfer_predict as transfer


TITLES = {"V":"J018","H":"J019"}
PREVIOUS = {"V":"J017-stress","H":"J018-review"}
KEYS = {stage:tuple(f"{stage}{i}" for i in range(jr.panel.PANELS[stage][1])) for stage in TITLES}
HERE = Path(__file__).resolve().parent


def permission(stage,receipt,manifest,hash_value):
    if (manifest["stage"]!=stage or manifest["readback"]!=PREVIOUS[stage]
            or manifest["readback_sha256"]!=hash_value or not manifest["review"]
            or manifest.get("training")!="D"):
        raise ValueError("No reviewed preceding evidence")
    eligible = {r["mode"] for r in receipt["decisions"] if r["status"]=="review"}
    allowed = tuple(manifest["approved"])
    if (not allowed or not set(allowed)<=eligible or len(set(allowed))!=len(allowed)
            or not set(allowed)<=set(transfer.REG.MODES)
            or len(receipt["decisions"])!=len(set(r["mode"] for r in receipt["decisions"]))):
        raise ValueError("No qualifying intervention")
    return allowed


def authorize(stage):
    if stage not in TITLES:
        raise ValueError("Unknown panel")
    manifest = HERE/f"{stage}_permission.json"
    if not manifest.is_file():
        raise ValueError("Panel closed: missing review")
    prior = base()/PREVIOUS[stage]
    receipt = verify(prior)
    allowed = permission(stage,receipt,read(manifest),digest(prior/"verified.json"))
    if stage=="H" and not set(allowed)<=set(authorize("V")[0]):
        raise ValueError("No matching V approval")
    pins = read(HERE/"D_lock.json")
    choices = read(HERE/"D_choice.json")
    models = {}
    src = [prior]
    for mode in allowed:
        folder = base()/f"J017-lock-{mode}"
        if (verify(folder)["files"]!=pins[mode]["files"]
                or receipt["source"][folder.name]!=digest(folder/"verified.json")):
            raise ValueError("Mismatched prediction tables")
        settings = transfer.frozen.load(folder,"J017-selection",mode)
        if settings[0]!=choices[mode]:
            raise ValueError("Mismatch with the committed D choice")
        models[mode] = settings
        src.append(folder)
    return allowed,models,sources(src),digest(manifest)


def seeded(path,spec,kinds=jr.panel.DESIGN):
    state = np.random.get_state()
    try:
        np.random.seed(spec["seed"])
        return jr.panel.generate(path,spec,kinds)
    finally:
        np.random.set_state(state)


def reproducible(path,spec,kinds=jr.panel.DESIGN):
    data = seeded(path,spec,kinds)
    signatures = [row["truth_sha256"] for row in data]
    with TemporaryDirectory(dir=path.parent) as tmp:
        check = seeded(Path(tmp)/"panel",spec,kinds)
        if (signatures!=[row["truth_sha256"] for row in check]
                or digest(path/"history.json")!=digest(Path(tmp)/"panel/history.json")):
            raise ValueError("Nondeterministic observations")
    return data


def driver():
    return {**jr.scripts(),**transfer.driver(),**code(__file__)}


def run(key,label):
    stage = key[:1]
    if (stage not in KEYS or key not in KEYS[stage] or task_cpus()!=4
            or Path(label).name!=label or not label.startswith(f"{TITLES[stage]}-{key}")
            or shutil.disk_usage(base()).free<200*1024**3):
        raise ValueError("Unregistered input, resources or trial name")
    cpus = jr.cli.sim.pin_cores(4)
    modes,models,source,permit = authorize(stage)
    builds = jr.identities()
    spec = jr.panel.design(key)
    initial = driver()
    dest = base()/label
    dest.mkdir()
    write(dest/"launch.json",dict(spec=spec,cpus=cpus,modes=modes,job=os.environ["SLURM_JOB_ID"],
          permission=permit,driver=initial,dependencies={p:version(p) for p in ("dendropy","pyvolve","numpy")},
          base=digest(SPEED/"head35/panel/freeze.json"),recovery=digest(REC/"frozen01.json"),
          tools={k:digest(shutil.which(k)) for k in ("mafft","FastTree")}))
    (dest/"tmp").mkdir()
    os.environ["TMPDIR"] = str(dest/"tmp")
    clock = {}
    with timed(clock,"regenerate"):
        inputs = reproducible(dest/"panel",spec)
        write(dest/"inputs.json",inputs)
    trials,effort,visible = [],[],{}
    for m in modes:
        (dest/m).mkdir()
    for i,item in enumerate(inputs):
        view = item["condition"]
        results = jr.exercise(dest,item,int(key[1:]),i,builds,clock)
        table(dest/f"{view}.tsv",results)
        if any(r["status"]!="complete" for r in results):
            raise ValueError("Unavailable control")
        trials.extend(results)
        for mode in modes:
            name = f"{view}-{mode}-R138"
            subclock = {}
            record,visible[name] = transfer.forecast(dest/name,dest/mode,key,view,models[mode],2,subclock)
            effort.append(record)
            clock.update({mode+":"+k:v for k,v in subclock.items()})
    table(dest/"runs.tsv",trials)
    table(dest/"effort.tsv",effort)
    products = {str(f.relative_to(dest)):digest(f) for m in modes for f in (dest/m).glob("*.npz")}
    updated = authorize(stage)
    if (updated[0]!=modes or updated[2:]!=(source,permit) or initial!=driver()
            or builds!=jr.identities() or len(products)!=len(modes)*len(inputs)):
        raise ValueError("Drift or missing predictions")
    finish(dest,clock,source,initial,permission=permit,products=products,observed=visible,
           modes=modes,spec=spec,history=digest(dest/"panel/history.json"))


if __name__=="__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("key",choices=sum(KEYS.values(),()))
    ap.add_argument("output")
    arg = ap.parse_args()
    run(arg.key,arg.output)
