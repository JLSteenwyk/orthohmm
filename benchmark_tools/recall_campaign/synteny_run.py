"""R507..509. Accuracy-only transfers with the frozen CLI and CPU monitor."""
import os
from pathlib import Path
import shutil
import sys
from unittest.mock import patch

import fresh_cli
import synteny_panel as panel
from common import BUILD,HERE,PIN,REC,SPEED,digest,read,task_cpus,write
from panel import rows
from timed_results import fingerprint

tools=fresh_cli.timing
ARMS={"original":"R507","recovery":"R508","of":"R509"}
CORES=8
MEMORY=32*1024**3


def inputs(dataset):
    panel.verify_pins()
    path=REC/("results/R506-"+dataset)
    entry,=(r for r in rows(HERE/"R506_jobs.tsv") if r["dataset"]==dataset)
    stamp=entry["sha256"]
    receipt=read(path/"verified.json")
    if (digest(path/"verified.json")!=stamp or receipt["dataset"]!=dataset
        or receipt["code"]!=digest(panel.__file__) or
        any(digest(path/k)!=v for k,v in receipt["files"].items())):
        raise ValueError("Changed input")
    expected={Path(k).name:v for k,v in receipt["files"].items() if k.startswith("input/")}
    if len(expected)!=len(receipt["names"]):
        raise ValueError("Wrong taxon set")
    return path/"input",expected,stamp


def command(arm,mode,dest,executable):
    if arm not in ARMS or mode not in ("seq","phy"):
        raise ValueError("Invalid combination")
    method=("of-" if arm=="of" else "new-")+mode
    command=tools.command_for(method,dest,executable,"mafft")
    for key in (("-t","-a") if arm=="of" else ("-c",)):
        command[command.index(key)+1]=str(CORES)
    if arm=="recovery":
        command.append("--family_recovery")
    return method,command


def runtime(arm,dest):
    freeze=SPEED/"head35/panel/freeze.json"
    if digest(freeze)!=PIN["panel_sha256"]:
        raise ValueError("Unverified tools")
    data=read(freeze)
    env=dict(CUDA_VISIBLE_DEVICES="",PYTHONHASHSEED="0",NUMPY_MADVISE_HUGEPAGE="0",
          OPENBLAS_NUM_THREADS="1",MKL_NUM_THREADS="1",OMP_NUM_THREADS="1",NUMBA_NUM_THREADS="4",
          PYTHONDONTWRITEBYTECODE="1",PYTHONNOUSERSITE="1",NUMBA_CACHE_DIR=str(dest/"cache"),
          TMPDIR=str(dest/"tmp"))
    if arm=="of":
        prefix=Path(data["spec"]["of"])
        package,=prefix.glob("lib/python*/site-packages/orthofinder")
        executor=prefix/"bin/orthofinder"
        if digest(executor)!=data["identity"]["files"][str(executor)]:
            raise ValueError("Wrong executable")
        env.update(PATH=f"{package}/bin:{prefix}/bin:/usr/bin:/bin",PYTHONPATH="")
        info=dict(tools={str(executor):digest(executor)},code=data["identity"]["builds"]["of"])
    else:
        executor=sys.executable
        receipt=None
        if arm=="recovery":
            doc=REC/"frozen01.json"
            if digest(doc)!=PIN["production_candidate"]["freeze_sha256"]:
                raise ValueError("New recovery build")
            receipt=read(doc)
        build=REC/receipt["build"] if receipt else BUILD
        package=build/"orthohmm"
        env.update(PATH=data["spec"]["path"],PYTHONPATH=os.pathsep.join(
                    dict.fromkeys([str(build),str(BUILD)])),OMP_NUM_THREADS="4")
        child=dict(os.environ,**env)
        code,apps,leiden=fresh_cli.software(build,dict(child,NUMBA_CACHE_DIR=str(dest/"probe")),
                                           dest,receipt)
        info=dict(tools=apps,code=code,leiden=leiden)
    return executor,dict(package=str(package),environment=env,**info)


def check_files(dest,expected,info):
    if ({p.name:digest(p) for p in (dest/"input").iterdir()}!=expected
            or tools.files_in(Path(info["package"]))!=info["code"]
            or any(digest(k)!=v for k,v in info["tools"].items())):
        raise ValueError("Changed inputs or software")


def run(dest,dataset,arm,mode):
    if task_cpus()!=CORES or shutil.disk_usage(dest.parent).free<180*1024**3:
        raise ValueError("Insufficient resources")
    with patch.object(tools,"MEMORY",MEMORY):
        task,group=tools.scope()
    cores=tools.pin_cores(CORES)
    peers=tools.siblings(cores)
    if len(peers)!=CORES:
        raise ValueError("Wrong physical count")
    folder,expected,stamp=inputs(dataset)
    dest.mkdir()
    for sub in ("input","tmp","probe","cache"):
        (dest/sub).mkdir()
    if arm!="of":
        (dest/"out").mkdir()
    for name in sorted(expected):
        shutil.copyfile(folder/name,dest/"input"/name)
    executable,info=runtime(arm,dest)
    method,cmd=command(arm,mode,dest,executable)
    check_files(dest,expected,info)
    tag=dict(dataset=dataset,arm=arm,mode=mode,method=method,job=os.environ["SLURM_JOB_ID"])
    manifest=dict(**tag,**info,command=cmd,inputs=expected,source=stamp,cores=cores,
                memory=MEMORY,runner=digest(__file__),monitor=digest(tools.__file__))
    write(dest/"manifest.json",manifest)
    print(tag,cores,flush=True)
    result=tools.measure(dest,cmd,dict(os.environ,**info["environment"]),task,group,set(cores),peers)
    write(dest/"resources.json",result)
    if result["exit"] or result["oom_kills"] or result["affinity_violations"]:
        raise ValueError("Aborted or invalid resource use")
    check_files(dest,expected,info)
    tools.check_cli_settings(dest,manifest,CORES)
    verified=tools.validate(dest,method)
    if arm!="of":
        if bool(read(dest/"metrics.json")["metadata"].get("family_recovery"))!=(arm=="recovery"):
            raise ValueError("Unexpected recovery setting")
        verified["primary"]=fingerprint(dest)
    write(dest/"validation.json",verified)
    write(dest/"verified.json",dict(**tag,files={p.name:digest(p) for p in dest.iterdir() if p.is_file()}))
    print("verified",verified["genes"],verified["groups"],flush=True)


if __name__=="__main__":
    dataset,arm,mode=sys.argv[1:4]
    name="-".join((ARMS[arm],dataset,mode))
    if len(sys.argv)>4:
        name+="-"+sys.argv[4]
    run(REC/"results"/name,dataset,arm,mode)
