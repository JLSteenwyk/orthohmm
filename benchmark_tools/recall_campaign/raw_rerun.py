"""R827. Recompute each matched arm in a minimal, isolated project subset."""
import json
import os
import shutil
import subprocess
import sys

from common import HERE, REC, digest, frozen, read, task_cpus, timed, write
import matched_sources
import raw_sources
import reader_env
from report import table
from validation_register import records


BUNDLE = ("raw_score.py","direct_groups.py","direct_qfo.py","standalone_check.py",
          "R826_sources.tsv","R696_inputs.tsv","R696_products.tsv","R667_inventory.tsv")
PROGRAM = """
import sys,json
from pathlib import Path
sys.path.insert(0,str(Path.cwd()))
import raw_score as direct
spec = json.load(sys.stdin)
study = direct.Study(spec["study"],Path(spec["input"]),Path(spec["reference"]))
observed = []
for job in spec["tasks"]:
    method,arm,location = job
    observed.extend(study.read(method,arm,Path(location)))
    print(method,arm,"done",file=sys.stderr,flush=True)
if any(k in sys.modules for k in ("benchmark_tools","orthohmm","reference","scores")):
    raise RuntimeError("Non-portable score path")
print(json.dumps(observed,allow_nan=False))
"""


def tasks(ds):
    for name,mode in (("OrthoHMM2-Seq","seq"),("OrthoHMM2-Phy","phy")):
        yield name,"control",str(frozen(ds,mode)/"out")
        row, = records("R222_ledger",dataset=ds,mode=mode)
        label = row["experiment"]
        root = REC/("production" if label=="R139" else "confirmation")/f"{label}-{ds}-{mode}"
        if digest(root/"verified.json")!=row["execution"]:
            raise ValueError("Wrong CLI run")
        yield name,"recovery",str(root/"out")
    if ds!="ygob":
        for key,parser,r,*_ in matched_sources.inventory(ds):
            yield matched_sources.MAP[key],"external",r["path"]


def run(name):
    _,ds = name.split("-")
    if task_cpus()!=1 or shutil.disk_usage(REC).free<220*2**30:
        raise ValueError("Wrong resources")
    dest = REC/"results"/name
    dest.mkdir()
    packet = dest/"packet"
    packet.mkdir()
    log = {}
    with timed(log,"inputs"):
        stamp, = records("R750_jobs")
        if digest(REC/"results/R750-all/verified.json")!=stamp["sha256"]:
            raise ValueError("Wrong reader environment")
        exe = REC/"results/R750-all/venv/bin/python"
        for key in BUNDLE:
            shutil.copyfile(HERE/key,packet/key)
        panel = list(tasks(ds))
        if len(panel)!=(4 if ds=="ygob" else 12) or len({(a,b) for a,b,c in panel})!=len(panel):
            raise ValueError("Incorrect panel")
        spec = dict(study=ds,input=str(frozen(ds,"seq")/"input"),
                    reference=str(raw_sources.roots()[ds]),tasks=panel)
    with timed(log,"readback"):
        result = subprocess.run([str(exe),"-B","-I","-c",PROGRAM],env=reader_env.isolated(dest),
                                cwd=packet,input=json.dumps(spec),stdout=subprocess.PIPE,text=True,check=True)
        rows = json.loads(result.stdout)
        if len(rows)!=len(panel)*(3 if ds=="qfo" else 1):
            raise ValueError("Missing endpoint")
        table(dest/"scores.tsv",rows)
    write(dest/"verified.json",dict(job=os.environ["SLURM_JOB_ID"],dataset=ds,script=digest(__file__),
          clock=log,setup=stamp["sha256"],packet={k:digest(packet/k) for k in BUNDLE},
          files={"scores.tsv":digest(dest/"scores.tsv")}))


if __name__=="__main__":
    run(*sys.argv[1:])
