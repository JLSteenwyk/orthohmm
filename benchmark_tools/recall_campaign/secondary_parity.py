"""R810. Independently compare the pre-threshold arrays of the two R809 runs."""
from hashlib import sha256
import os
import sys

import numpy as np

from common import HERE, REC, digest, read, write
from panel import rows
from report import table
from screen_report import cost


def compare(a, b, kind):
    if (a.shape != b.shape or a.dtype != b.dtype or a.ndim != (2 if kind=="pending" else 1)
            or not a.flags.c_contiguous or not b.flags.c_contiguous):
        raise ValueError("Array layout mismatch")
    integer = kind in ("pending", "raw")
    if (a.dtype != (np.int32 if integer else np.float64) or not np.isfinite(a).all()
            or np.any(a < (-1 if kind=="pending" else 0))):
        raise ValueError("Invalid array")
    if not np.array_equal(a.view(np.uint8), b.view(np.uint8)):
        raise ValueError("Different " + kind + " bytes")
    return sha256(a).hexdigest()


def block(paths, row, threshold):
    code = int(row["block"])
    arrays = {}
    for key, field in (("pending", "pending"), ("raw", "raw"),
                       ("norm", "normalized"), ("eval", "evalues")):
        a,b = [np.load(p/f"block-{code}-{key}.npy",mmap_mode="r",allow_pickle=False) for p in paths]
        if compare(a,b,key) != row[field]:
            raise ValueError("Inconsistent receipt")
        arrays[key] = a
    pending = arrays["pending"]
    raw, norm, values = (arrays[k] for k in ("raw","norm","eval"))
    n = len(raw)
    mask = values < threshold
    q, _ = np.nonzero(pending >= 0)
    if (n != len(norm) or n != len(values) or n != len(q) or n != int(row["proposals"])
            or pending.shape[1] != int(row["width"]) or int(mask.sum()) != int(row["significant"])
            or int(raw.max(initial=0)) != int(row["max_raw"])
            or sha256(q.astype(np.int32)).hexdigest() != row["query"]
            or sha256(pending[pending>=0]).hexdigest() != row["target"]):
        raise ValueError("Population difference")
    return dict(block=code, queries=len(pending), width=pending.shape[1], proposals=n,
                positive=int(mask.sum()), rejected=int((~mask).sum()), equality=int((values==threshold).sum()),
                raw_zero=int((raw==0).sum()), raw_max=int(raw.max(initial=0)),
                raw_wide=int((raw>32767).sum()), verified_bytes=sum(v.nbytes for v in arrays.values()))


def confirm(backend):
    folder = REC/"results"/("R809-"+backend)
    path = folder/"verified.json"
    record = read(path)
    cost(path)
    if (record["dataset"] != backend or record["script"] != digest(HERE/"secondary_matrix.py")
            or record["driver"] != digest(HERE/"recovery_replay.py")
            or record["parent"] != digest(REC/"results/R708-qfo/verified.json")
            or any(digest(folder/k) != v for k, v in record["files"].items())):
        raise ValueError("Unexpected execution")
    checks, = rows(folder/"checks.tsv")
    anchor, = rows(HERE/"R772_crosscheck.tsv")
    if (checks["cpus"] != "4" or checks["final"] != anchor["final"]
            or any(checks[k] != prior[k] for prior in rows(HERE/"R709_checks.tsv")
                   for k in checks if k!="cpus" and not k.endswith("_wall"))):
        raise ValueError("Unexpected recovery checks")
    return folder, checks, digest(path)


def run(label):
    dest = REC/"results"/label
    dest.mkdir()
    a, prior, native = confirm("native")
    b, _, scalar = confirm("scalar")
    if any(digest(a/k) != digest(b/k) for k in ("blocks.tsv","choices.tsv")):
        raise ValueError("Different scores, grouping or choices")
    choices = list(rows(a/"choices.tsv"))
    blocks = list(rows(a/"blocks.tsv"))
    settings = read(REC/"confirmation/R144-qfo-seq/metrics.json")
    threshold = float(settings["metadata"]["evalue_threshold"])
    details = [block((a,b),r,threshold) for r in blocks]
    if ([r["block"] for r in details] != list(range(len(details)))
            or [int(r["taxon"]) for r in choices] != list(range(settings["counts"]["species"]))
            or sum(r["width"] for r in details) != len(choices)
            or any(r["queries"] != int(prior["recovery_representatives"]) for r in details)
            or sum(int(r["proposed"]) for r in choices) != int(prior["recovery_candidates"])
            or sum(r["proposals"] for r in details) != int(prior["recovery_candidates"])
            or sum(r["positive"] for r in details) != int(prior["recovery_significant_hits"])):
        raise ValueError("Population did not close")
    total = dict(native=native, scalar=scalar, blocks=len(blocks), targets=len(choices),
                 requests=sum(int(r["requests"]) for r in choices),
                 raw_max=max(r["raw_max"] for r in details),
                 **{k:sum(r[k] for r in details) for k in
                    ("proposals","positive","rejected","equality","raw_zero","raw_wide","verified_bytes")},
                 threshold=threshold, partition=prior["final"])
    print(total,flush=True)
    table(dest/"parity.tsv",[total])
    table(dest/"blocks.tsv",details)
    write(dest/"verified.json",dict(job=os.environ["SLURM_JOB_ID"], dataset="qfo",
          script=digest(__file__), files={p.name:digest(p) for p in dest.glob("*.tsv")}))


if __name__ == "__main__":
    run(sys.argv[1])
