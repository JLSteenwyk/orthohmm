"""Fresh matched-resource runs, including startup, using the previous panel's timing boundary."""
import argparse
import fcntl
import os
from pathlib import Path
import shutil
import socket
import subprocess
import sys
import time

from common import ARCHIVE,BUILD,HERE,PIN,REC,SPEED,PHY,digest,read,write,task_cpus
sys.path.insert(0,str(HERE.parent/"speed_campaign"))
import panel_run as timing
import transfer_stability as transfer


def panel_input(dataset,mode):
    if dataset in ("ob4","ob8","ob"):
        size={"ob4":4,"ob8":8,"ob":12}[dataset]
        source,files=timing.inputs(ARCHIVE,size)
        prior=SPEED/f"head35/panel/b1-{size:02d}-new-{mode}"
    else:
        source,files=transfer.inputs(ARCHIVE,dataset)
        prior=SPEED/f"head35/verify36/{dataset}-{mode}/new/result"
    if read(prior/"manifest.json")["inputs"]!=files:
        raise ValueError("Nonidentical inputs")
    return source,files


def software(build,env,dest,receipt):
    panel=SPEED/"head35/panel/freeze.json"
    previous=SPEED/"head35/verify36/transfer.json"
    if digest(panel)!=PIN["panel_sha256"] or digest(previous)!=PIN["transfer_sha256"]:
        raise ValueError("Changed frozen inventory")
    ref=read(panel)["identity"]
    expected=receipt["files"] if receipt else ref["builds"]["new"]
    for folder,record in ((BUILD,ref["builds"]["new"]),(build,expected)):
        if timing.files_in(folder/"orthohmm")!=record:
            raise ValueError("Build changed: "+str(folder))
    probe="""import json,orthohmm,leidenalg._c_leiden
from orthohmm.search import prefilter,engine
assert prefilter._load_c_prefilter() and engine.is_c_available()
print(json.dumps([orthohmm.__file__,leidenalg._c_leiden.__file__]))"""
    import json
    entry,ext=json.loads(subprocess.check_output([sys.executable,"-c",probe],env=env,cwd=dest,text=True))
    native=read(previous)["runtimes"]["new"]
    if (Path(entry).resolve().parent!=build/"orthohmm" or Path(ext).resolve()!=Path(native["extension"])
            or digest(ext)!=native["sha256"]):
        raise ValueError("Unverified production package")
    tools={tool:digest(tool) for tool in (sys.executable,
        *(shutil.which(k,path=env["PATH"]) for k in ("mafft","FastTree")))}
    if not tools or any(ref["files"].get(k)!=v for k,v in tools.items()):
        raise ValueError("Unexpected production runtime")
    return expected,tools,native


def run(args,dest):
    if task_cpus()!=32:
        raise ValueError("Require 32 physical cores")
    task,group=timing.scope()
    cpus=timing.pin_cores(32)
    peers=timing.siblings(cpus)
    if len(peers)!=32:
        raise ValueError("SMT siblings")
    if args.dataset=="ygob" and args.pilot:
        raise ValueError("No exposure on pilots")
    receipt=read(REC/args.receipt) if args.receipt else None
    if receipt and not args.pilot and receipt["status"]!="frozen":
        raise ValueError("Unfrozen candidate")
    if not args.pilot and not args.freeze_sha:
        raise ValueError("Supply freeze digest")
    if args.receipt and args.freeze_sha and digest(REC/args.receipt)!=args.freeze_sha:
        raise ValueError("Different freeze receipt")
    build=REC/receipt["build"] if receipt else BUILD
    source,files=panel_input(args.dataset,args.mode)
    free=shutil.disk_usage(dest.parent).free
    if free<args.min_free_gib*1024**3:
        raise ValueError("Insufficient space")
    dest.mkdir()
    for sub in ("input","out","cache","tmp","probe"):
        (dest/sub).mkdir()
    for name in sorted(files):
        shutil.copyfile(source/name,dest/"input"/name)
    def check_inputs():
        if {p.name:digest(p) for p in (dest/"input").iterdir()}!=files:
            raise ValueError("Unexpected input changes")
    check_inputs()
    base=read(SPEED/"head35/panel/freeze.json")
    env=dict(PATH=base["spec"]["path"],PYTHONPATH=os.pathsep.join(dict.fromkeys([str(build),str(BUILD)])),
        CUDA_VISIBLE_DEVICES="",NUMPY_MADVISE_HUGEPAGE="0",PYTHONHASHSEED="0",OMP_NUM_THREADS="4",
        NUMBA_NUM_THREADS="4",OPENBLAS_NUM_THREADS="1",MKL_NUM_THREADS="1",NUMBA_CACHE_DIR=str(dest/"cache"),
        TMPDIR=str(dest/"tmp"),PYTHONDONTWRITEBYTECODE="1",PYTHONNOUSERSITE="1")
    child=dict(os.environ,**env)
    code,tools,native=software(build,dict(child,NUMBA_CACHE_DIR=str(dest/"probe")),dest,receipt)
    method="new-"+args.mode
    command=timing.command_for(method,dest,sys.executable,"mafft")
    if receipt and not args.unmodified:
        command.append("--family_recovery")
    if any(any((dest/p).iterdir()) for p in ("cache","out","tmp")):
        raise ValueError("Stale directory")
    manifest=dict(method=method,mode=args.mode,dataset=args.dataset,job=os.environ["SLURM_JOB_ID"],
        pilot=args.pilot,recovery=bool(receipt and not args.unmodified),host=socket.gethostname(),cpus=cpus,
        sibling_cpus=sorted(peers),load=os.getloadavg(),free_bytes=free,memory_limit=timing.MEMORY,
        command=command,inputs=files,package=str(build/"orthohmm"),code=code,tools=tools,leiden=native,
        freeze_sha=digest(REC/args.receipt) if receipt else PIN["panel_sha256"],
        environment=env,runner=digest(__file__),monitor=digest(timing.__file__),launch_time=time.time())
    write(dest/"manifest.json",manifest)
    print("start",args.dataset,args.mode,len(files),manifest["job"],manifest["load"],flush=True)
    data=timing.measure(dest,command,child,task,group,set(cpus),peers)
    write(dest/"resources.json",data)
    print(data,flush=True)
    if data["exit"] or data["oom_kills"] or data["affinity_violations"]:
        raise ValueError("Exit, OOM or CPU affinity violation")
    check_inputs()
    if timing.files_in(build/"orthohmm")!=code or any(digest(t)!=sha for t,sha in tools.items()):
        raise ValueError("Software changed during run")
    timing.check_timing_settings(dest,manifest)
    metrics=read(dest/"metrics.json")
    if bool(metrics["metadata"].get("family_recovery",False))!=manifest["recovery"]:
        raise ValueError("Wrong recovery setting")
    products=timing.validate(dest,method)
    if manifest["recovery"] and args.mode=="phy":
        path=dest/"out"/PHY
        products.update(recovery_sha256=digest(path/"orthohmm_recovery.tsv"),
                        recovery=read(path/"provenance_manifest.json")["family_recovery"])
    write(dest/"validation.json",products)
    write(dest/"verified.json",dict(job=manifest["job"],dataset=args.dataset,mode=args.mode,
          files={k.name:digest(k) for k in dest.iterdir() if k.is_file()}))
    print(products,flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("dataset",choices=("ob4","ob8","ob","three","qfo","ygob"))
    p.add_argument("mode",choices=("seq","phy"))
    p.add_argument("name")
    p.add_argument("--pilot",action="store_true")
    p.add_argument("--receipt")
    p.add_argument("--freeze-sha")
    p.add_argument("--unmodified",action="store_true")
    p.add_argument("--min-free-gib",type=int,default=180)
    args=p.parse_args()
    parent=REC/"production"
    parent.mkdir(exist_ok=True)
    with (parent/".timing.lock").open("a") as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        run(args,parent/args.name)
