"""Fresh biological confirmation on a separate CPU budget, excluded from matched timings."""
import argparse
import os
import shutil
import socket
import subprocess
import sys
import time
from common import BUILD,REC,SPEED,PHY,task_cpus,digest,read,write
from fresh_cli import panel_input,software,timing


def validate_receipt(path,freeze):
    if digest(path)!=freeze:
        raise ValueError("Freeze checksum")
    x=read(path)
    if x["status"]!="frozen" or x["dirty"]:
        raise ValueError("Require clean frozen candidate")
    return x


def execute(name,dataset,mode,freeze):
    cores=task_cpus()
    if cores not in (4,8,12,16):
        raise ValueError("Use an independent, non-timing allocation")
    cpus=timing.pin_cores(cores)
    source,files=panel_input(dataset,mode)
    receipt=validate_receipt(REC/"frozen01.json",freeze)
    build=REC/receipt["build"]
    dest=REC/"confirmation"/name
    free=shutil.disk_usage(REC).free
    if free<200*1024**3:
        raise ValueError("Storage headroom")
    dest.mkdir(parents=True)
    for sub in ("input","out","cache","tmp","probe"):
        (dest/sub).mkdir()
    for f in sorted(files):
        shutil.copyfile(source/f,dest/"input"/f)
    def check():
        if {p.name:digest(p) for p in (dest/"input").iterdir()}!=files:
            raise ValueError("Input manifest")
    check()
    base=read(SPEED/"head35/panel/freeze.json")
    env=dict(PATH=base["spec"]["path"],PYTHONPATH=os.pathsep.join([str(build),str(BUILD)]),
         CUDA_VISIBLE_DEVICES="",NUMPY_MADVISE_HUGEPAGE="0",PYTHONHASHSEED="0",OMP_NUM_THREADS="4",
         NUMBA_NUM_THREADS="4",OPENBLAS_NUM_THREADS="1",MKL_NUM_THREADS="1",NUMBA_CACHE_DIR=str(dest/"cache"),
         TMPDIR=str(dest/"tmp"),PYTHONDONTWRITEBYTECODE="1",PYTHONNOUSERSITE="1")
    child=dict(os.environ,**env)
    code,tools,native=software(build,dict(child,NUMBA_CACHE_DIR=str(dest/"probe")),dest,receipt)
    method="new-"+mode
    cmd=timing.command_for(method,dest,sys.executable,"mafft")
    cmd[cmd.index("-c")+1]=str(cores)
    cmd.append("--family_recovery")
    if any(any((dest/p).iterdir()) for p in ("cache","out","tmp")):
        raise ValueError("Nonempty scientific destination")
    manifest=dict(method=method,mode=mode,dataset=dataset,job=os.environ["SLURM_JOB_ID"],
        scope="accuracy_only",recovery=True,host=socket.gethostname(),cpus=cpus,free_bytes=free,
        command=cmd,inputs=files,package=str(build/"orthohmm"),code=code,tools=tools,leiden=native,
        freeze_sha=freeze,environment=env,runner=digest(__file__),launch_time=time.time(),load=os.getloadavg())
    write(dest/"manifest.json",manifest)
    print("start",dataset,mode,len(files),manifest["job"],manifest["load"],flush=True)
    with (dest/"native.log").open("xb") as log:
        subprocess.run(cmd,cwd=dest,env=child,stdout=log,stderr=subprocess.STDOUT,check=True)
    check()
    if timing.files_in(build/"orthohmm")!=code or any(digest(t)!=sha for t,sha in tools.items()):
        raise ValueError("Software changed during run")
    timing.check_cli_settings(dest,manifest,cores)
    metrics=read(dest/"metrics.json")
    if metrics["metadata"].get("family_recovery") is not True:
        raise ValueError("Not recovery")
    products=timing.validate(dest,method)
    if mode=="phy":
        path=dest/"out"/PHY
        products.update(recovery_sha256=digest(path/"orthohmm_recovery.tsv"),
                        recovery=read(path/"provenance_manifest.json")["family_recovery"])
    write(dest/"validation.json",products)
    write(dest/"verified.json",dict(job=manifest["job"],dataset=dataset,mode=mode,
          final_load=os.getloadavg(),files={k.name:digest(k) for k in dest.iterdir() if k.is_file()}))
    print(products,flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("dataset",choices=("ob","qfo","three","ygob"))
    p.add_argument("mode",choices=("seq","phy"))
    p.add_argument("name")
    p.add_argument("--freeze",required=True)
    a=p.parse_args()
    execute(a.name,a.dataset,a.mode,a.freeze)
