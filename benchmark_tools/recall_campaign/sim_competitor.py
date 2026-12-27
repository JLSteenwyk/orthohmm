"""R650..652. One matched OrthoFinder 3.1.5 call per case and mode; no tuning."""
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
from time import monotonic

import sim_cli as sim
import confirmation_design as design
import synteny_run as of
from common import HERE,REC,digest,read,task_cpus,write
from panel import rows
from report import table

PINNED = dict(confirmation_design="462abdaa3e9ee464263f34821a6e2987726f6b48c44b560c3c3676e39d905bf5",
    R149_scores="aeb25d2f3e73919c7edb1535801d9eaa9c5b553ce8836c37ee067b01aec0cbae",
    R150_scores="51e23259d35922ae586bfd61cd2fbf3c1090b678c8421537738384814bd6c611",
    R151_scores="f5187e49243281941f39d80d80ed08ca55eb546a4809546a69e65f96313ac134",
    R152_scores="edf83867aeffce8e399fa1c20304f951c6bcbe312612613007a6002ad5f00f30")
FAMILIES = {"seq":"R651","phy":"R652"}
ROOT = REC/"results"
NCPU = 4


def compact_hash(obj):
    return hashlib.sha256(json.dumps(obj,sort_keys=True,separators=(",",":")).encode()).hexdigest()


def plan_by_mode(records):
    if len(records)!=80 or len({(r["condition"],r["seed"]) for r in records})!=80:
        raise ValueError("Not all 80 locked cases")
    for i,meta in enumerate(records):
        for mode,label in FAMILIES.items():
            yield dict(batch=label+"p"+str(i//10),index=i,mode=mode,**meta)


def inputs():
    if any(digest(HERE/(f+".tsv"))!=sha for f,sha in PINNED.items()):
        raise ValueError("Changed confirmation records")
    data = list(rows(HERE/"confirmation_design.tsv"))
    manifests = []
    for code,stage,sha in design.SIMULATIONS:
        receipt = REC/"simulation"/stage/"verified.json"
        if digest(receipt)!=sha or read(receipt)["stage"]!=stage:
            raise ValueError("Unmatched simulation generation receipt")
        manifests.extend(read(receipt)["datasets"])
    for a,b in zip(data,manifests,strict=True):
        if (int(a["seed"]),a["condition"],a["truth"])!=(b["seed"],b["condition"],b["truth_sha256"]):
            raise ValueError("Different case")
    return data,manifests


def materialize(meta,doc):
    prep = sim.case_inputs(doc,meta["phase"])
    name,truth,files,owners,species = prep
    inventory = {Path(f["absolute_path"]).name:f["sha256"] for f in files}
    if (compact_hash(sorted(inventory.items()))!=meta["input_digest"] or
            len(owners)!=int(meta["genes"]) or len(species)!=int(meta["proteomes"]) or
            len(inventory)!=len(species) or len(truth["ortholog_pairs"])!=int(meta["positive_pairs"])):
        raise ValueError("Wrong simulated cohort")
    return prep,inventory


def tools(dest):
    exe,info = of.runtime("of",dest)
    if of.tools.files_in(Path(info["package"]))!=info["code"]:
        raise ValueError("Unverified OrthoFinder")
    return exe,info,compact_hash([info["tools"],info["code"]])


def lock(dest):
    dest.mkdir()
    design.check_build()
    records,manifests = inputs()
    _,_,tool = tools(dest)
    for record,doc in zip(records,manifests,strict=True):
        materialize(record,doc)
    job = os.environ["SLURM_JOB_ID"]
    table(dest/"plan.tsv",list(plan_by_mode(records)))
    write(dest/"verified.json",dict(job=job,tool=tool,code=digest(__file__),
               inputs=PINNED,files={"plan.tsv":digest(dest/"plan.tsv")}))


def command(dest,mode,exe):
    if mode not in FAMILIES:
        raise ValueError("Not a comparator method")
    args = of.tools.command_for("of-"+mode,dest,exe,"mafft")
    for arg in ("-t","-a"):
        args[args.index(arg)+1] = str(NCPU)
    return args


def selected(batch,sha):
    directory = ROOT/"R650-all"
    v = read(directory/"verified.json")
    if (digest(directory/"verified.json")!=sha or digest(__file__)!=v["code"] or
            v["inputs"]!=PINNED or digest(directory/"plan.tsv")!=v["files"]["plan.tsv"]):
        raise ValueError("Protocol drift")
    roster,records = inputs()
    plan = list(plan_by_mode(roster))
    if list(rows(directory/"plan.tsv"))!=[{k:str(x) for k,x in row.items()} for row in plan]:
        raise ValueError("Invalid case allocation")
    items = [(r,records[r["index"]]) for r in plan if r["batch"]==batch]
    if len(items)!=10:
        raise ValueError("No such batch")
    return v,items


def one(record,doc,dest,tool):
    if shutil.disk_usage(dest.parent).free < 200*1024**3:
        raise ValueError("Storage reserve reached")
    (name,_,files,_,_),expected = materialize(record,doc)
    mode = record["mode"]
    dest.mkdir()
    for directory in ("input","tmp","cache"):
        (dest/directory).mkdir()
    for f in files:
        p = Path(f["absolute_path"])
        shutil.copyfile(p,dest/"input"/p.name)
    exe,info,identity = tools(dest)
    if tool!=identity:
        raise ValueError("Tool identity drift")
    args = command(dest,mode,exe)
    of.check_files(dest,expected,info)
    write(dest/"command.json",dict(case=name,cmd=args,tool=tool,inputs=expected,env=info["environment"]))
    print(record["batch"],name,mode,flush=True)
    started = monotonic()
    with (dest/"native.log").open("x") as log:
        rc = subprocess.run(["/usr/bin/time","-f","%e %U %S %M","-o",str(dest/"elapsed.txt"),*args],
                 env=dict(os.environ,**info["environment"]),cwd=dest,stdout=log,stderr=subprocess.STDOUT)
    elapsed = monotonic()-started
    wall,user,system,rss = map(float,(dest/"elapsed.txt").read_text().splitlines()[-1].split())
    clock = dict(wall_s=elapsed,measured_wall=wall,cpu_s=user+system,max_process_kib=int(rss),
                 status=rc.returncode)
    write(dest/"clock.json",clock)
    rc.check_returncode()
    of.check_files(dest,expected,info)
    result = of.tools.validate(dest,"of-"+mode)
    write(dest/"validation.json",result)
    receipt = dict(**clock,case=name,mode=mode,genes=result["genes"],groups=result["groups"],
                   inputs=record["input_digest"],truth=record["truth"],partition=result["partition"],
                   mcl=result["mcl"],pair_set=result.get("pair_set"),tree=result.get("tree"),
                   files={p.name:digest(p) for p in dest.iterdir() if p.is_file()})
    write(dest/"verified.json",receipt)
    return dict(case=name,mode=mode,receipt=digest(dest/"verified.json"),**clock)


def run(batch,sha):
    if task_cpus()!=NCPU:
        raise ValueError("Require 4 CPUs")
    cores = sim.sim.pin_cores(NCPU)
    v,items = selected(batch,sha)
    dest = ROOT/batch
    dest.mkdir()
    manifest = dict(job=os.environ["SLURM_JOB_ID"],cores=cores,source=sha,code=digest(__file__),
                    tool=v["tool"],batch=batch,selected=[r for r,_ in items])
    write(dest/"manifest.json",manifest)
    measurements = []
    for record,doc in items:
        case = f"{record['condition']}_{record['seed']}"
        measurements.append(one(record,doc,dest/case,v["tool"]))
    table(dest/"cases.tsv",measurements)
    write(dest/"verified.json",dict(job=manifest["job"],source=sha,batch=batch,
               files={p.name:digest(p) for p in dest.iterdir() if p.is_file()}))
    print("verified",batch,len(items),flush=True)


if __name__=="__main__":
    if sys.argv[1:]==["lock"]:
        lock(ROOT/"R650-all")
    else:
        run(*sys.argv[1:])
