"""R323. Fresh-process 3x3 Latin square after primary Numba initialization."""
import os
from pathlib import Path
import subprocess
import sys
from unittest.mock import patch

import numpy as np
from numba import njit

import cold_recovery as study
from common import REC,digest,read,timed,write,task_cpus
from panel import rows
from report import table

ORDER = ("original","view","loop")


def view(flat, offsets, lengths):
    """Gather selected contiguous intervals, without a view list or JIT."""
    out = np.empty(lengths.sum(), dtype=np.uint8)
    src, dst = memoryview(flat), memoryview(out)
    pos = 0
    for start, length in zip(offsets, lengths):
        start, length = int(start), int(length)
        dst[pos:pos+length] = src[start:start+length]
        pos += length
    return out


@njit(cache=True,nogil=True)
def loop(flat,offsets,lengths):
    out = np.empty(lengths.sum(),np.uint8)
    pos = 0
    for i in range(len(lengths)):
        for j in range(lengths[i]):
            out[pos] = flat[offsets[i]+j]
            pos+=1
    return out


def order():
    for start in range(3):
        for j in range(3):
            yield start,j,ORDER[(start+j)%3]


def child(folder,tag):
    study.validate()
    if list(Path(os.environ["NUMBA_CACHE_DIR"]).rglob("*.nbc")):
        raise ValueError("Stale JIT state")
    clock = {}
    with timed(clock,"prepare"):
        inputs,counts = study.ready()
        # Warm the runtime with an unrelated primary kernel, never the gathering code.
        study.mt.prefilter._count_kmers(np.zeros(10,np.uint8),np.array([0],np.int64),
             np.array([10],np.int32),2,20,np.zeros(400,np.int32))
    func = {"original":study.mt.secondary._gather,"view":view,"loop":loop}[tag]
    with timed(clock,"cycles"),patch.object(study.mt.secondary,"_gather",func):
        records = study.profile(inputs,counts,task_cpus(),tag)
    write(folder/"result.json",dict(arm=tag,clock=clock,measurements=records))


def run(dest):
    study.validate()
    dest.mkdir()
    clock = {}
    known = REC/"results/R322-ob4"
    meta = read(known/"verified.json")
    if (meta["driver"]!=digest(study.__file__) or
            meta["files"]["stages.tsv"]!=digest(known/"stages.tsv")):
        raise ValueError("Missing profiler control")
    expected, = {r["signature"] for r in rows(known/"stages.tsv")}
    times,detail = [],[]
    for block,j,tag in order():
        path = dest/f"{block}_{j}_{tag}"
        path.mkdir()
        with timed(clock,path.name):
            subprocess.run([sys.executable,__file__,"child",str(path),tag],check=True,
                            env={**os.environ,"NUMBA_CACHE_DIR":str(path/"cache")})
        data = read(path/"result.json")
        current = data["measurements"]
        if data["arm"]!=tag or not current or any(r["signature"]!=expected for r in current):
            raise ValueError("Candidate or score mismatch")
        detail.extend(dict(block=block,position=j,**r) for r in current)
        for cycle in range(3):
            gather,total = [next(r for r in current if r["cycle"]==cycle and r["stage"]==k)
                            for k in ("_gather","total")]
            times.append(dict(block=block,position=j,arm=tag,cycle=cycle,signature=expected,
                total_wall_s=total["wall_s"],total_cpu_s=total["cpu_s"],
                gather_wall_s=gather["wall_s"],gather_cpu_s=gather["cpu_s"],
                peak_kib=data["clock"]["cycles"]["max_process_kib"],record=digest(path/"result.json")))
    table(dest/"contrast.tsv",times)
    table(dest/"stages.tsv",detail)
    write(dest/"verified.json",dict(job=os.environ["SLURM_JOB_ID"],dataset="ob4",clock=clock,
         driver=digest(__file__),parent=digest(known/"verified.json"),
         files={p.name:digest(p) for p in dest.iterdir() if p.is_file()}))


if __name__=="__main__":
    if sys.argv[1]=="child":
        child(Path(sys.argv[2]),sys.argv[3])
    else:
        run(REC/"results"/sys.argv[1])
