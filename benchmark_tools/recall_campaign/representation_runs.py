"""R782. Independent installed CLI runs for the R780 packaging challenge."""
from itertools import product
import os
from pathlib import Path
import shutil
import subprocess
import sys

from common import HERE,REC,digest,read,task_cpus,write
from report import table
import representations as rep
import simulate_check as sim
import standalone_check as src
import stock_replay as stock


BASE = REC/"results"
INPUTS = BASE/"R781-all"
MIN_FREE = 200*2**30


def signature():
    scripts = [__file__,rep.__file__,sim.__file__,stock.__file__,stock.reader_env.__file__,
               src.__file__,HERE/rep.PROTOCOL,HERE/"BEST_CONFIG.json",HERE/"R781_inputs.tsv",
               HERE/"R781_jobs.tsv",INPUTS/"verified.json",stock.APP/"verified.json",
               HERE.parent/"speed_campaign/profile_cli.py"]
    return sim.canonical([digest(p) for p in scripts])


def panel(part):
    stamp = INPUTS/"verified.json"
    job, = sim.rows("R781_jobs")
    if (digest(stamp)!=job["sha256"] or read(stamp)["script"]!=digest(rep.__file__)
            or read(stamp)["protocol"]!=digest(HERE/rep.PROTOCOL)
            or read(stamp)["files"]["inputs.tsv"]!=digest(INPUTS/"inputs.tsv")):
        raise ValueError("Unexpected repackaging")
    rows = sim.rows("R781_inputs")
    for row in rows:
        if row.pop("dataset")!="all":
            raise ValueError("Unexpected input set")
    if rows!=list(src_file(INPUTS/"inputs.tsv")):
        raise ValueError("Unmatched transformation register")
    if len(rows)!=400 or len({(rep.identity(r),r["kind"]) for r in rows})!=400:
        raise ValueError("Incomplete plan")
    by_seed = {}
    for phase in sim.PHASES:
        seeds = sorted({int(r["seed"]) for r in rows if r["phase"]==phase})
        if part<len(seeds):
            by_seed[phase] = str(seeds[part])
    selected = [r for r in rows if r["seed"]==by_seed.get(r["phase"])]
    if part not in range(10) or len(selected)!=(45 if part<5 else 35):
        raise ValueError("Incorrect part size")
    return selected


def src_file(path):
    import csv
    with path.open() as handle:
        yield from csv.DictReader(handle,delimiter="\t")


def path(root,entry,mode,arm):
    return root/rep.identity(entry)/entry["kind"]/mode/arm


def metrics(data,mode,arm,n):
    m = data["metadata"]
    if (data["status"]!="complete" or m["search_result_order"]!="canonical"
            or (m["cpu_budget"],m["search_workers"],m["search_threads_per_worker"],
                m["search_total_threads"])!=(n,1,n,n)
            or m.get("family_recovery",False) is not (arm=="recovery")
            or any((s in data["stages"])!=(arm=="recovery")
                   for s in ("family_recovery","missing_taxon_search"))
            or ("phylogeny" in data["stages"])!=(mode=="phy")):
        raise ValueError("Inconsistent CLI budget or settings")


def receipt(directory):
    keys = ("native.log","command.json","execution.json","time.tsv","metrics.json")
    return sim.canonical([(k,digest(directory/k)) for k in keys if (directory/k).is_file()])


def run_one(dest,row,source,mode,arm,setup,cores):
    child = path(dest,row,mode,arm)
    out = child/"out"
    n = 1 if row["kind"]=="one" else 4
    if shutil.disk_usage(dest).free<MIN_FREE:
        raise OSError("Insufficient free disk for optional reruns")
    out.mkdir(parents=True)
    exe,env,info = setup
    env = dict(env,OMP_NUM_THREADS=str(n),NUMBA_NUM_THREADS=str(n),PYTHONFAULTHANDLER="1")
    args = src.command(source,child,n,mode,arm)
    args[0] = exe
    write(child/"command.json",args)
    use = cores[:n]
    write(child/"execution.json",dict(commit=info["commit"],leiden=info["leiden"],affinity=use,
          threads={k:env[k] for k in ("OMP_NUM_THREADS","NUMBA_NUM_THREADS","OPENBLAS_NUM_THREADS",
                                     "MKL_NUM_THREADS")},input_digest=row["observed"],map=row["mapping"]))
    cmd = ["/usr/bin/time","-o","time.tsv","-f","%e\t%U\t%S\t%M\t%x",
           "/usr/bin/taskset","-c",",".join(map(str,use)),*args]
    with (child/"native.log").open("x") as f:
        result = subprocess.run(cmd,cwd=child,env=env,stdout=f,stderr=subprocess.STDOUT)
    seconds,user,system,rss,code = (child/"time.tsv").read_text().splitlines()[-1].split()
    status = "complete" if result.returncode==0 else "failed"
    if (result.returncode==0)!=(int(code)==0):
        raise ValueError("Incorrect time receipt")
    if result.returncode==0:
        metrics(read(child/"metrics.json"),mode,arm,n)
    row = dict(case=rep.identity(row),phase=row["phase"],seed=row["seed"],condition=row["condition"],
               mode=mode,arm=arm,kind=row["kind"],cpus=n,status=status,code=result.returncode,
               wall_s=float(seconds),cpu_s=round(float(user)+float(system),2),max_process_kib=int(rss),
               reported=receipt(child))
    write(child/"attempt.json",row)
    print(*[row[k] for k in ("case","kind","mode","arm","status","wall_s")],flush=True)
    return row


def run(name,expected):
    from fresh_cli import timing
    if task_cpus()!=4 or signature()!=expected:
        raise ValueError("Unexpected runtime or driver")
    cores = list(timing.pin_cores(4))
    part = int(name.split("-p")[1])
    selected = panel(part)
    dest = BASE/name
    dest.mkdir()
    setup = stock.environment(dest)
    attempts = []
    for row in selected:
        source,_,_ = rep.audit(row,BASE,INPUTS)
        for mode,arm in product(src.MODES,src.ARMS):
            attempts.append(run_one(dest,row,source,mode,arm,setup,cores))
        if rep.footprint(source)!=row["observed"]:
            raise ValueError("Input changed during job")
    table(dest/"attempts.tsv",attempts)
    if signature()!=expected or len(attempts)!=4*len(selected):
        raise ValueError("Driver or run roster changed")
    write(dest/"verified.json",dict(job=os.environ["SLURM_JOB_ID"],dataset=f"p{part}",driver=expected,
          installation=digest(stock.APP/"verified.json"),source=digest(INPUTS/"verified.json"),
          files={"attempts.tsv":digest(dest/"attempts.tsv")}))


if __name__=="__main__":
    run(*sys.argv[1:])
