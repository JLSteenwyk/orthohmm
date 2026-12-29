"""D+U study. One authorized comparison on each unopened panel, T before V before H."""
import argparse
from importlib.metadata import version
import os
from pathlib import Path
import shutil
from tempfile import TemporaryDirectory

import joint_runs as jr
from common import REC,SPEED,digest,read,task_cpus,timed,write
from joint_evidence import base,code,finish,sources,verify
from report import table
import held_control as prior
import mixed_apply as apply
import mixed_lock as lock
import stress_runs as stress


KINDS = ("marker",)*40+("single",)*20+("recent",)*20+("ancient",)*22+("mixed",)*32
STAGES = {"T":"J025","V":"J026","H":"J027"}
PREVIOUS = {"T":lock.SELECTION,"V":"J025-review","H":"J026-review"}
KEYS = dict(T=tuple(f"T{i}" for i in range(8)),**prior.KEYS)
HERE = Path(__file__).resolve().parent


def specification(key):
    if key not in KEYS.get(key[:1],()):
        raise ValueError("Unregistered history")
    if not key.startswith("T"):
        return jr.panel.design(key)
    i = int(key[1:])
    return dict(key=key,seed=291228001+i,taxa=19 if i<4 else 29,
           model="lg" if i%4<2 else "jtt",rate=.48 if i%2==0 else 1.03,clustered=False)


def permission(stage,receipt,manifest,identity):
    if (manifest.get("training")!="D+U" or manifest.get("stage")!=stage or
            manifest.get("readback")!=PREVIOUS[stage] or manifest.get("digest")!=identity
            or not manifest.get("review")):
        raise ValueError("New training requires separate approval")
    selected = tuple(manifest["approved"])
    if stage=="T":
        eligible = {m for m,r in receipt["choice"].items() if r is not None}
    else:
        expected = "T" if stage=="V" else "V"
        decisions = receipt["decisions"]
        if receipt["stage"]!=expected or len({r["mode"] for r in decisions})!=len(decisions):
            raise ValueError("Incorrect preceding review")
        eligible = {r["mode"] for r in decisions if r["status"]=="review"}
    if (not selected or len(set(selected))!=len(selected)
            or not set(selected)<=eligible.intersection(lock.cases.MODES)):
        raise ValueError("No panel access")
    return selected


def authorize(stage):
    if stage not in STAGES:
        raise ValueError("Unknown stage")
    manifest = HERE/f"DU_{stage}_permit.json"
    if not manifest.is_file():
        raise ValueError("Closed: no reviewed permission")
    root = base()
    directory = root/PREVIOUS[stage]
    receipt = verify(directory)
    modes = permission(stage,receipt,read(manifest),digest(directory/"verified.json"))
    if stage!="T" and not set(modes)<=set(authorize("T" if stage=="V" else "V")[0]):
        raise ValueError("Cannot admit new modes")
    pins = read(HERE/"DU_lock.json")
    choices = read(HERE/"DU_choice.json")
    settings = {}
    files = [directory]
    for mode in modes:
        path = root/f"J024-lock-{mode}"
        if (verify(path)["files"]!=pins[mode]["files"] or
                pins[mode]["digest"]!=digest(path/"verified.json") or
                (stage!="T" and receipt["source"][path.name]!=pins[mode]["digest"])):
            raise ValueError("Model drift")
        settings[mode] = lock.load(path,mode)
        if choices[mode]!=settings[mode][0]:
            raise ValueError("Changed policy")
        files.append(path)
    return modes,settings,sources(files),digest(manifest)


def reproduce(folder,spec,kinds=KINDS):
    trial = stress.sh.generate(folder,spec,kinds)
    with TemporaryDirectory(dir=folder.parent) as temp:
        duplicate = stress.sh.generate(Path(temp)/"panel",spec,kinds)
        if (trial["truth_sha256"]!=duplicate["truth_sha256"] or
                digest(folder/"history.json")!=digest(Path(temp)/"panel/history.json")):
            raise ValueError("Nondeterministic stress history")
        for entry in (trial,duplicate):
            jr.case_inputs(entry)
    return [trial]


def paired_recovery(dest,item,key,builds,clock):
    data = jr.case_inputs(item)
    case = stress.reference(item,data[3])
    write(dest/"summary.json",stress.summarize(item,case))
    records = []
    for i,m in enumerate(stress.order(key)):
        label = f"stress-{m}-R138"
        with timed(clock,label):
            r = jr.run_arm(dest/label,m,"R138",data,builds)
        checks = stress.verify_trial(dest/label,r,case)
        records.append(dict(key=key,position=i,view="stress",**r,**checks))
    if (records[0]["hit_key"]!=records[1]["hit_key"] or
            jr.case_inputs(item)!=data):
        raise ValueError("Inconsistent recovered controls")
    return records


def driver():
    return {**stress.driver(),**lock.driver(),**apply.driver(),**code(__file__,prior)}


def run(key,label):
    stage = key[:1]
    spec = specification(key)
    if (task_cpus()!=4 or Path(label).name!=label or not label.startswith(f"{STAGES[stage]}-{key}")
            or shutil.disk_usage(base()).free<200*1024**3):
        raise ValueError("Trial or allocation not permitted")
    modes,models,source,permit = authorize(stage)
    cpus = jr.cli.sim.pin_cores(4)
    builds,initial = jr.identities(),driver()
    dest = base()/label
    dest.mkdir()
    write(dest/"launch.json",dict(job=os.environ["SLURM_JOB_ID"],spec=spec,driver=initial,
          cpus=cpus,permission=permit,modes=modes,source=source,base=digest(SPEED/"head35/panel/freeze.json"),
          recovery=digest(REC/"frozen01.json"),tools={m:digest(shutil.which(m)) for m in ("mafft","FastTree")},
          dependencies={m:version(m) for m in ("dendropy","pyvolve","numpy","scipy","biopython")}))
    (dest/"tmp").mkdir()
    os.environ["TMPDIR"] = str(dest/"tmp")
    clock,arms,effort,visible = {},[],[],{}
    with timed(clock,"regenerate"):
        simulate = reproduce if stage=="T" else prior.reproducible
        data = simulate(dest/"panel",spec)
        write(dest/"inputs.json",data)
    for m in modes:
        (dest/m).mkdir()
    for idx,item in enumerate(data):
        view = item["condition"]
        if stage=="T":
            results = paired_recovery(dest,item,key,builds,clock)
        else:
            results = jr.exercise(dest,item,int(key[1:]),idx,builds,clock)
        if any(r["status"]!="complete" for r in results):
            raise ValueError("Unavailable reference")
        table(dest/f"{view}.tsv",results)
        arms.extend(results)
        for mode in modes:
            name = f"{view}-{mode}-R138"
            cost = {}
            row,visible[name] = apply.forecast(dest/name,dest/mode,key,view,models[mode],2,cost)
            effort.append(row)
            clock.update({mode+":"+k:v for k,v in cost.items()})
    table(dest/"runs.tsv",arms)
    table(dest/"effort.tsv",effort)
    products = {str(f.relative_to(dest)):digest(f) for m in modes for f in (dest/m).glob("*.npz")}
    updated = authorize(stage)
    if (updated[0]!=modes or updated[2:]!=(source,permit) or initial!=driver()
            or builds!=jr.identities() or len(products)!=len(modes)*len(data)):
        raise ValueError("Changed sources or missing projections")
    finish(dest,clock,source,initial,permission=permit,products=products,observed=visible,
           modes=modes,spec=spec,history=digest(dest/"panel/history.json"))


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("key",choices=sum(KEYS.values(),()))
    parser.add_argument("output")
    cfg = parser.parse_args()
    run(cfg.key,cfg.output)
