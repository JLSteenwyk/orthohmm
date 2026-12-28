"""R1009. One CLI per allocation in a complete four-way small-input design."""
from collections import Counter
import fcntl
import hashlib
import json
from math import isfinite
import os
from pathlib import Path
import shutil
import sys
from types import SimpleNamespace

from common import ARCHIVE,HERE,PIN,REC,digest,read,task_cpus,write
import fresh_cli
import paired_timing as paired
from panel import rows
from report import table

ROOT = REC/"production"
PLAN = HERE/"R1009_plan.tsv"
MONITOR = "176f5efca7b8b4d445ec9dc563601e672ebcedbed7185b94d06acf758531bdd6"
FIXED = {"DIRECT_WINDOW.md":"f154a36f599babd566b58fa9f7e963f35d944833bcd645cee4bd1d7b5407b1f4",
         "R178b_controls.tsv":"0995670222153a823e8845b06e3c641894bb8b576201dfb53a58ff85cd38edd9",
         "R179_records.tsv":"bee5078f0488c065c979c6d8acced088453cc95b870e2b53fa8d8d5111086490",
         "../speed_campaign/panel_check.py":"8bbc9334de9d7e37aaf2f34bcf603b7b205dc25f63120636a14967452caae846",
         "../speed_campaign/panel_design.py":"34d4c54d9ce929914903461a1000e620d22c2740dc7ae58b0545dd0ec3c1779a"}


def checksum(obj):
    return hashlib.sha256(json.dumps(obj,sort_keys=True,separators=(",",":")).encode()).hexdigest()


def design():
    for i,block in enumerate("ABCD"):
        for j,method in enumerate(paired.panel.order(4,i,True),1):
            arm,mode = method.split("-")
            name = "OrthoHMM2" if arm=="new" else "OrthoFinder"
            yield dict(run="R1009-"+block.lower()+str(j),block=block,position=j,
                       configuration=name+"-"+mode.title(),method=method,proteomes=4,
                       genes=73266,cores=32,memory_gib=128,
                       freeze=paired.FREEZE if arm=="new" else PIN["panel_sha256"])


def balanced(plan):
    methods = set(paired.panel.HEAD_TO_HEAD)
    edges = Counter()
    for i in range(4):
        run = [r["method"] for r in plan[4*i:4*i+4]]
        if set(run)!=methods or set(r["method"] for r in plan[i::4])!=methods:
            raise ValueError("Incomplete position balance")
        edges.update(zip(run,run[1:]))
    if len(plan)!=16 or edges!=Counter((x,y) for x in methods for y in methods if x!=y):
        raise ValueError("Incomplete predecessor balance")


def builds():
    if (digest(paired.PANEL/"freeze.json")!=PIN["panel_sha256"] or
            digest(fresh_cli.__file__)!=paired.RUNNER or digest(fresh_cli.timing.__file__)!=MONITOR or
            any(digest(HERE/p)!=v for p,v in FIXED.items())):
        raise ValueError("Frozen design or runner")
    paired.check_build()
    base = read(paired.PANEL/"freeze.json")
    spec = base["spec"]
    if not spec["head_to_head"] or sys.executable!=spec["python"]:
        raise ValueError("Environment")
    of = Path(spec["of"])
    package, = of.glob("lib/python*/site-packages/orthofinder")
    binary = of/"bin/orthofinder"
    ref = base["identity"]
    if (fresh_cli.timing.files_in(package)!=ref["builds"]["of"] or
            digest(binary)!=ref["files"][str(binary)]):
        raise ValueError("OrthoFinder installation")
    for m in ("seq","phy"):
        _,files = fresh_cli.panel_input("ob4",m)
        prior = read(paired.PANEL/f"b1-04-of-{m}/manifest.json")
        if (files!=base["inputs"]["4"] or len(files)!=4 or prior["inputs"]!=files or
                prior["package"]!=str(package) or prior["runner"]!=MONITOR):
            raise ValueError("Earlier inputs")
    return base


def locked(base):
    frozen = dict(input_sha=checksum(base["inputs"]["4"]),launcher=digest(__file__),
                  protocol=FIXED["DIRECT_WINDOW.md"],runner=paired.RUNNER,monitor=MONITOR)
    plan = [dict(**r,**frozen) for r in design()]
    balanced(plan)
    return plan


def lock():
    plan = locked(builds())
    if (PLAN.exists() or shutil.disk_usage(ROOT).free<200*2**30 or
            any((ROOT/r["run"]).exists() for r in plan)):
        raise ValueError("Too late to lock or insufficient free space")
    table(PLAN,plan)
    print(digest(PLAN))


def schedule(stamp,base):
    plan = locked(base)
    if digest(PLAN)!=stamp or list(rows(PLAN))!=[{k:str(v) for k,v in r.items()} for r in plan]:
        raise ValueError("Plan differs")
    return plan


def settings(folder,m,r,base):
    if (m["method"]!=r["method"] or m["host"].split(".")[0]!="bizon" or
            m["memory_limit"]!=128*2**30 or len(set(m["cpus"]))!=32 or
            m["inputs"]!=base["inputs"]["4"] or checksum(m["inputs"])!=r["input_sha"]):
        raise ValueError("Ineligible CLI settings")
    if m["method"].startswith("new-"):
        plan = dict(mode=m["method"][4:],arm="candidate",dataset="ob4",size=4,freeze=paired.FREEZE)
        transfer = paired.SPEED/"head35/verify36/transfer.json"
        if digest(transfer)!=PIN["transfer_sha256"]:
            raise ValueError("Runtime receipt changed")
        paired.audit_manifest(folder,m,plan,read(HERE/"R138_frozen.json"),base,
                              read(transfer)["runtimes"]["new"])
    else:
        paired.panel.verify_frozen_run(folder,m,base)
        prior = paired.PANEL/("b1-04-"+m["method"])
        original = read(prior/"manifest.json")
        expected = {k:v.replace(str(prior),str(folder)) for k,v in original["environment"].items()}
        if (m["diagnostic"] or m["size"]!=4 or m["runner"]!=MONITOR or m["environment"]!=expected
                or m["tools"]!=original["tools"] or m["package"]!=original["package"]):
            raise ValueError("OrthoFinder settings")


def eligibility(folder,r,base):
    m = read(folder/"manifest.json")
    cost = read(folder/"resources.json")
    evidence = read(folder/"validation.json")
    settings(folder,m,r,base)
    if (not all(isfinite(cost[k]) for k in ("wall_s","cpu_s","utilization","peak_anon_bytes",
            "peak_rss_bytes","task_memory_peak_bytes","other_busy_cores","busy_siblings")) or
            cost["exit"] or cost["oom_kills"] or cost["affinity_violations"] or
            cost["wall_s"]<=0 or cost["cpu_s"]<=0 or min(cost["task_memory_peak_bytes"],
            cost["peak_anon_bytes"],cost["peak_rss_bytes"])<=0 or
            evidence["genes"]!=73266 or evidence["groups"]<=0):
        raise ValueError("Execution or measurement")
    paired.panel.recheck_resources(folder,cost,m)
    paired.panel.check_timing_settings(folder,m)
    return m,cost,evidence


def run(name,stamp):
    if task_cpus()!=32:
        raise ValueError("32 physical cores required")
    with (ROOT/".timing.lock").open("a") as handle:
        fcntl.flock(handle,fcntl.LOCK_EX|fcntl.LOCK_NB)
        base = builds()
        plan = schedule(stamp,base)
        r, = [v for v in plan if v["run"]==name]
        folder = ROOT/name
        idx = plan.index(r)
        free = shutil.disk_usage(ROOT).free
        if (free<(190 if idx else 200)*2**30 or folder.exists() or
                not (REC/"results/R962-ob4/verified.json").is_file() or
                any(not (ROOT/v["run"]/"direct.json").is_file() for v in plan[:idx]) or
                any((ROOT/v["run"]).exists() for v in plan[idx+1:])):
            raise ValueError("Space, predecessor or prior run")
        print("Direct comparison",name,r["configuration"],flush=True)
        if r["method"].startswith("new-"):
            args = SimpleNamespace(dataset="ob4",mode=r["method"][4:],pilot=False,
                                   receipt="frozen01.json",freeze_sha=paired.FREEZE,
                                   unmodified=False,min_free_gib=190)
            fresh_cli.run(args,folder)
        else:
            args = SimpleNamespace(archive=ARCHIVE,method=r["method"],size=4,dest=folder,
                                   prefix=Path(base["spec"]["of"]),gene_strategy="auto",
                                   famsa=None,diagnostic=False)
            fresh_cli.timing.run(args)
        m,_,_ = eligibility(folder,r,base)
        if m["job"]!=os.environ["SLURM_JOB_ID"] or digest(__file__)!=r["launcher"]:
            raise ValueError("Slurm allocation or launcher")
        write(folder/"direct.json",dict(**r,job=m["job"],plan=stamp,free=free,
              files={p.name:digest(p) for p in folder.iterdir() if p.is_file()}))


if __name__=="__main__":
    run(*sys.argv[1:])
