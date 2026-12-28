"""Small auditable, write-once research outputs on the private study volume."""
from importlib.metadata import version
import os
from pathlib import Path

from common import digest, read, write


def code(*modules):
    sources = [Path(__file__), *(Path(m) if isinstance(m,str) else Path(m.__file__) for m in modules)]
    if len({p.name for p in sources})!=len(sources):
        raise ValueError("Ambiguous sources")
    return {p.name:digest(p) for p in sources}


def verify(root):
    seal = read(root/"verified.json")
    if not seal["files"] or any(digest(root/k)!=v for k,v in seal["files"].items()):
        raise ValueError("Modified input evidence")
    return seal


def sources(paths):
    if len({p.name for p in paths})!=len(paths):
        raise ValueError("Ambiguous source names")
    return {p.name:digest(p/"verified.json") for p in paths}


def finish(dest,clock,inputs,driver,**extra):
    if not dest.is_dir() or not driver:
        raise ValueError("Missing evidence")
    files = {p.name:digest(p) for p in sorted(dest.iterdir()) if p.is_file()}
    if not files:
        raise ValueError("No products")
    deps = {p:version(p) for p in ("numpy","numba","scipy","scikit-learn","biopython")}
    write(dest/"verified.json",dict(job=os.environ.get("SLURM_JOB_ID"),clock=clock,
            dependencies=deps, source=inputs, driver=driver, files=files, **extra))


def base():
    return Path(os.environ["OH_JOINT"])
