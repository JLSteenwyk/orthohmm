"""Read-only bindings to the frozen production runs; no inference from research sources."""
from contextlib import contextmanager
import hashlib
import json
import os
from pathlib import Path
import resource
import time

import numpy as np


HERE = Path(__file__).resolve().parent
ARCHIVE = Path(os.environ.get("OH_ARCHIVE", HERE.parents[2] / "orthohmm"))
WORK = ARCHIVE / "benchmarks/work"
SPEED = WORK / "speed_20261221"
REC = WORK / "recall_20261225"
BUILD = SPEED / "head35/new"
PIN = json.loads((HERE / "BEST_CONFIG.json").read_text())
DATASETS = ("ob", "three", "qfo", "ygob")
WORKING = "orthohmm_working_res"
PHY = "orthohmm_phylogeny"


def digest(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for chunk in iter(lambda: handle.read(2**20), b""):
            h.update(chunk)
    return h.hexdigest()


def read(path):
    return json.loads(Path(path).read_text())


def write(path, obj):
    with Path(path).open("x") as f:
        json.dump(obj, f, indent=2, sort_keys=True, allow_nan=False)
        f.write("\n")


def frozen(dataset, mode="phy"):
    if dataset not in DATASETS or mode not in ("seq", "phy"):
        raise ValueError((dataset, mode))
    branch = SPEED / "head35"
    if dataset == "ob":
        return branch / "panel" / f"b1-12-new-{mode}"
    return branch / "verify36" / f"{dataset}-{mode}" / "new/result"


def verify():
    import orthohmm.orthohmm as app
    import leidenalg._c_leiden as leiden
    base = SPEED / "head35"
    panel, transfer = base / "panel/freeze.json", base / "verify36/transfer.json"
    if digest(panel) != PIN["panel_sha256"] or digest(transfer) != PIN["transfer_sha256"]:
        raise ValueError("Frozen run inventory changed")
    code = read(panel)["identity"]["builds"]["new"]
    package = Path(app.__file__).resolve().parent
    lib = read(transfer)["runtimes"]["new"]
    if (package != BUILD / "orthohmm" or not code
            or any(digest(package / p) != sha for p, sha in code.items())
            or Path(leiden.__file__).resolve() != Path(lib["extension"])
            or digest(leiden.__file__) != lib["sha256"]):
        raise ValueError("Not the verified native build or Leiden extension")
    return digest(panel), digest(transfer)


def task_cpus():
    n = int(os.environ["SLURM_CPUS_PER_TASK"])
    if not 1 <= n <= len(os.sched_getaffinity(0)):
        raise ValueError("Incorrect CPU allocation")
    return n


def labels(groups, n):
    result = np.full(n, -1, dtype=np.int32)
    total = 0
    for i, group in enumerate(groups):
        if not len(group):
            raise ValueError("Empty group")
        result[group] = i
        total += len(group)
    if total != n or (result < 0).any():
        raise ValueError("Not a complete partition")
    return result


def read_groups(path, ids, *, named=False):
    with path.open() as stream:
        for row in stream:
            genes = row.split()
            if named and not genes[0].endswith(":"):
                raise ValueError("Missing group name")
            yield [ids[g] for g in genes[int(named):]]


def equivalent(left, right):
    if left.shape != right.shape or min(left.min(), right.min()) < 0:
        return False
    a = np.full(left.max() + 1, -1, dtype=np.int32)
    b = np.full(right.max() + 1, -1, dtype=np.int32)
    a[left], b[right] = right, left
    return np.array_equal(a[left], right) and np.array_equal(b[right], left)


def usage():
    return tuple(resource.getrusage(who) for who in (resource.RUSAGE_SELF, resource.RUSAGE_CHILDREN))


@contextmanager
def timed(log, name):
    start, before = time.monotonic(), usage()
    print(name, time.strftime("%FT%TZ", time.gmtime()), flush=True)
    yield
    after = usage()
    log[name] = dict(wall_s=time.monotonic() - start,
                     cpu_s=sum(a.ru_utime + a.ru_stime - b.ru_utime - b.ru_stime
                               for a, b in zip(after, before)),
                     max_process_kib=max(a.ru_maxrss for a in after))
    print(name, log[name], flush=True)
