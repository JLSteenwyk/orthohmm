"""Unmodified production CLI and native endpoint scoring on small simulation panels."""
import argparse
import os
from pathlib import Path
import shutil
import subprocess
import sys
import time

from common import ARCHIVE, BUILD, HERE, PIN, REC, WORKING, digest, read, task_cpus, verify, write
# Load the frozen package before legacy research helpers modify sys.path.
sys.path.insert(0,str(BUILD))
import orthohmm.orthohmm
import leidenalg._c_leiden
sys.path.insert(0,str(HERE.parent/"speed_campaign"))
import simulation_screen as sim
from panel_run import command_for
from benchmark_tools.simulation_method_outputs import load_predictions
from benchmark_tools.simulation_conditions import score_pairs
from report import table


def identity(build):
    return {p.relative_to(build/"orthohmm").as_posix():digest(p) for p in sorted((build/"orthohmm").rglob("*"))
            if p.is_file() and p.suffix in (".py",".so")}


def case_inputs(row,stage):
    if stage=="dev":
        name,truth,records,owners,species=sim.prepare(ARCHIVE,row)
    else:
        name=f"{row['condition']}_{row['seed']}"
        truth=read(row["truth"])
        if digest(row["truth"])!=row["truth_sha256"]:
            raise ValueError("Truth checksum")
        folder=Path(row["input"]).parent
        records=[dict(r,absolute_path=str(folder/r["path"])) for r in
                 truth.get("prepared_inputs",truth.get("inputs"))]
        owners,species=sim.input_universe(records,truth)
        if set(Path(row["input"]).iterdir())!={Path(r["absolute_path"]) for r in records}:
            raise ValueError("Input mismatch")
    if not owners or any(digest(r["absolute_path"])!=r["sha256"] for r in records):
        raise ValueError("Unvalidated simulation inputs")
    return name,truth,records,owners,species


def run_arm(dest,mode,prepared,build):
    name,truth,records,owners,species=prepared
    dest.mkdir()
    (dest/"input").mkdir()
    (dest/"out").mkdir()
    for r in records:
        f=Path(r["absolute_path"])
        target=dest/"input"/f.name
        shutil.copyfile(f,target)
        if digest(target)!=r["sha256"]:
            raise ValueError("Changed input")
    cmd=command_for("new-"+mode,dest,sys.executable,"mafft")
    cmd[cmd.index("-c")+1]="4"
    if build!=BUILD:
        cmd.append("--family_recovery")
    env={**os.environ,"PYTHONPATH":os.pathsep.join(dict.fromkeys([str(build),str(BUILD)])),
         "OMP_NUM_THREADS":"4","NUMBA_NUM_THREADS":"4","OPENBLAS_NUM_THREADS":"1","MKL_NUM_THREADS":"1"}
    write(dest/"command.json",dict(cmd=cmd,build=str(build),inputs={r["path"]:r["sha256"] for r in records}))
    t=time.monotonic()
    with (dest/"native.log").open("x") as log:
        run=subprocess.run(["/usr/bin/time","-f","%e %U %S %M","-o",str(dest/"elapsed.txt"),*cmd],
                           cwd=dest,env=env,stdout=log,stderr=subprocess.STDOUT)
    elapsed=time.monotonic()-t
    wall,user,syscpu,mem=map(float,(dest/"elapsed.txt").read_text().splitlines()[-1].split())
    base=dict(mode=mode,case=name,wall_s=elapsed,measured_wall=wall,cpu_s=user+syscpu,max_process_kib=mem,
              status="complete",predicted_pairs=None,tp=None,fp=None,fn=None,precision=None,recall=None,
              f1=None,coverage=None,reason=None)
    if run.returncode:
        if mode!="phy":
            raise RuntimeError(f"Failed Seq simulation {name}")
        base.update(sim.failure(run.returncode,(dest/"native.log").read_text()))
        return base
    simulation_method=sim.METHOD if mode=="phy" else sim.SEQUENCE_METHOD
    pairs,files=load_predictions(simulation_method,dest/"out",owners,species)
    score=score_pairs(pairs,truth["ortholog_pairs"],owners)
    if score["duplicate_prediction_rows"] or score["undefined_ratios"]:
        raise ValueError("Duplicate predictions or undefined ratio")
    work=dest/"out"/WORKING/"high_sensitivity_checkpoint"
    hit_files=[work/("hit_"+k+".npy") for k in ("queries","targets","scores")]
    write(dest/"audit.json",dict(result=score,outputs={p.name:digest(p) for p in files+hit_files},
        metrics=digest(dest/"metrics.json")))
    for k in ("precision","recall","f1","tp","fp","fn","predicted_pairs"):
        base[k]=score[k]
    base["coverage"]=score["pair_endpoint_coverage"]
    return base


def evaluate(args,dest):
    if task_cpus()!=4:
        raise ValueError("Require four physical CPUs")
    cores=sim.pin_cores(4)
    verify()
    build=args.build.resolve()
    snapshot=identity(build)
    if not snapshot or (build!=BUILD and (not args.freeze or read(args.freeze)["files"]!=snapshot)):
        raise ValueError("Unknown candidate")
    if args.stage=="dev":
        cases=sim.cases(ARCHIVE)
    else:
        if not args.manifest:
            raise ValueError("Require independent manifest")
        if not args.sha or digest(args.manifest)!=args.sha or read(args.manifest)["stage"]!=args.stage:
            raise ValueError("Unpinned case manifest")
        cases=read(args.manifest)["datasets"]
        seeds=set(row["seed"] for row in cases)
        start,end=PIN[args.stage+"_seeds"]
        count=2 if args.stage=="additional_large" else 7
        if (seeds!=set(range(start,end+1)) or len(cases)!=len(seeds)*count or
            len(set((r["seed"],r["condition"]) for r in cases))!=len(cases)):
            raise ValueError("Mismatch in reserved seeds")
    selected=cases[args.start:args.end]
    if not selected:
        raise ValueError("No cases")
    write(dest/"inputs.json",dict(code=digest(__file__),build=snapshot,cpus=cores,
        stage=args.stage,start=args.start,end=args.end,job=os.environ["SLURM_JOB_ID"],
        cases=[(r["condition"],r["seed"],r["truth_sha256"]) for r in selected]))
    rows=[]
    for row in selected:
        prepared=case_inputs(row,args.stage)
        d=dest/prepared[0]
        d.mkdir()
        for mode in ("seq","phy"):
            out=run_arm(d/mode,mode,prepared,build)
            record=dict(condition=row["condition"],seed=row["seed"],**out)
            rows.append(record)
            write(d/(mode+".json"),record)
            print(record,flush=True)
    if snapshot!=identity(build):
        raise ValueError("Build changed")
    table(dest/"scores.tsv",rows)
    write(dest/"verified.json",dict(job=os.environ["SLURM_JOB_ID"],stage=args.stage,count=len(selected),
          files={p.name:digest(p) for p in dest.iterdir() if p.is_file()}))


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("run")
    p.add_argument("--build",type=Path,default=BUILD)
    p.add_argument("--freeze",type=Path)
    p.add_argument("--manifest",type=Path)
    p.add_argument("--sha")
    p.add_argument("--stage",choices=("dev","validation","recheck","final","additional_large"),default="dev")
    p.add_argument("--start",type=int,default=0)
    p.add_argument("--end",type=int)
    args=p.parse_args()
    dest=REC/f"results/{args.run}"
    dest.mkdir(parents=True)
    evaluate(args,dest)
