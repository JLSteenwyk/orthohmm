"""Reproduce documented installations off the working PYTHONPATH using new venvs."""
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import venv

from common import HERE, REC, digest, read, task_cpus, write
from report import table
from wheel_build import PROBE, inventory, release


SIM = ("Pyvolve==1.1.0", "biopython==1.86", "ete3==3.1.3", "six==1.16.0", "networkx==2.8.8",
       "numpy==2.2.6", "scipy==1.15.3")
APP = ("numpy==2.2.6", "numba==0.65.0", "llvmlite==0.47.0", "igraph==1.0.0",
       "leidenalg==0.11.0", "dendropy==5.0.8")
RUNTIME = """
from importlib import metadata
import json,site,sys,os
from pathlib import Path
local = {d.name: d.version for d in metadata.distributions()}
if (sys.prefix == sys.base_prefix or site.ENABLE_USER_SITE or 'PYTHONPATH' in os.environ or
        any(not Path(d.locate_file('')).is_relative_to(sys.prefix) for d in metadata.distributions())):
    raise ValueError('Non-isolated environment')
print(json.dumps(local,sort_keys=True))
"""


def isolated(dest, cpus=1):
    root = dest / "venv"
    temp = dest / "temp"
    temp.mkdir()
    return dict(HOME=str(dest), PATH=str(root / "bin") + os.pathsep + os.environ["PATH"],
                PYTHONHASHSEED="0", PYTHONNOUSERSITE="1", PYTHONDONTWRITEBYTECODE="1",
                NUMBA_CACHE_DIR=str(dest / "cache"), OPENBLAS_NUM_THREADS="1",
                OMP_NUM_THREADS=str(cpus), NUMBA_NUM_THREADS=str(cpus), MKL_NUM_THREADS="1",
                MAKEFLAGS="-j1", CUDA_VISIBLE_DEVICES="", TMPDIR=str(temp))


def run(name, role):
    if task_cpus() != 1 or role not in ("simulation", "application"):
        raise ValueError("Single-worker setup only")
    dest = REC / "results" / name
    if shutil.disk_usage(dest.parent).free < 200 * 1024**3:
        raise ValueError("Preserve space for release checks")
    dest.mkdir()
    env = isolated(dest)
    root = dest / "venv"
    venv.EnvBuilder(with_pip=True).create(root)
    exe = str(root / "bin/python")
    pip = [exe, "-m", "pip", "--isolated", "--disable-pip-version-check", "--no-cache-dir",
           "--timeout", "30", "--retries", "1"]
    def call(args, wd=dest):
        return subprocess.run(args, cwd=wd, env=env, check=True)
    def probe(query):
        data = subprocess.check_output([exe, "-c", query], cwd=dest, env=env, text=True)
        return json.loads(data)

    write(dest / "initial.json", probe(RUNTIME))
    call(pip + ["install", "pip==26.0.1"])
    packages = SIM if role == "simulation" else APP
    call(pip + ["install", "--report", str(dest / "dependencies.json"), *packages])
    audit = {}
    if role == "simulation":
        probe("import pyvolve,ete3,numpy,scipy,networkx,Bio;print('{}')")
    else:
        src = dest / "application"
        src.mkdir()
        pin = release()
        repo = HERE.parents[2] / "orthohmm-application"
        with (dest / "app.tar").open("xb") as f:
            subprocess.run(["git","archive","--format=tar",pin["app"]],cwd=repo,stdout=f,check=True)
        call(["tar","xf",str(dest / "app.tar")], src)
        expected = {f:v for f,v in pin["files"].items() if f.endswith(".py")}
        if inventory(src / "orthohmm") != expected:
            raise ValueError("Unexpected source")
        call(pip + ["install", "--report", str(dest / "app.json"), "./application[phylogeny]"])
        call([exe,"-m","orthohmm","--help"])
        info = probe(PROBE)
        if not all(Path(p).is_relative_to(root) for p in (info["module"],info["leiden"],*info["libraries"])):
            raise ValueError("Foreign library")
        installed = inventory(Path(info["module"]).parent)
        if {f:v for f,v in installed.items() if f.endswith(".py")} != expected:
            raise ValueError("Installed Python mismatch")
        write(dest / "probe.json", dict(observed=info, installed=installed))
        audit = dict(archive=digest(dest / "app.tar"), commit=pin["app"],
                     probe=digest(dest / "probe.json"), leiden=digest(info["leiden"]))
    call(pip + ["check"])
    observed = probe(RUNTIME)
    pins = {k.lower():v for k,v in (s.split("==") for s in packages)}
    if not pins.items() <= {k.lower():v for k,v in observed.items()}.items():
        raise ValueError("Pins changed")
    deps = read(dest / "dependencies.json")
    hashes = {item["metadata"]["name"].lower():item["download_info"]["archive_info"]["hashes"]["sha256"]
              for item in deps["install"]}
    data = [dict(role=role, package=n, version=v, direct=n.lower() in pins,
                 dependency_source_sha256=hashes.get(n.lower())) for n,v in sorted(observed.items())]
    table(dest / "inventory.tsv", data)
    write(dest / "verified.json", dict(job=os.environ["SLURM_JOB_ID"], dataset="all", role=role,
          driver=digest(__file__), python=sys.version, audit=audit,
          files={f:digest(dest / f) for f in ("initial.json","dependencies.json","inventory.tsv")}))


if __name__ == "__main__":
    run(sys.argv[1], sys.argv[2])
