"""R838. Recompute the secondary gate in log space, without a floating exponential."""
import os
import sys

import numpy as np

import stock_parity as check
from common import REC,digest,write
from report import table
from validation_register import records


def margins(raw, qlen, dbsize, stored, tlen, normalized, threshold=1e-4):
    if (len(raw)==0 or any(a.shape!=raw.shape for a in (qlen,dbsize,stored,tlen,normalized))
            or raw.dtype!=np.int32 or np.any(raw<=0) or np.any(qlen<=0)
            or np.any(dbsize<tlen) or np.any(tlen<=0) or not np.isfinite(stored).all()
            or np.any(stored<0) or not np.isfinite(normalized).all()):
        raise ValueError("Invalid numerical population")
    # Use published application constants for BLOSUM62, not Karlin-Altschul
    # values from a different scoring system or a pooled cross-taxon database.
    rate, k = .3176,.134
    log_ratio = np.log(k)+np.log(qlen.astype(float))+np.log(dbsize.astype(float))-np.log(threshold)-rate*raw
    passed = stored < threshold
    below = np.sqrt(qlen.astype(float)*tlen.astype(float))
    if not np.array_equal(passed,log_ratio<0) or not np.array_equal(normalized,raw/below):
        raise ValueError("Different normalized score or threshold decision")
    if np.min(np.abs(log_ratio))<=1e-10:
        raise ValueError("Decision requires extended precision")
    high = int((passed & (log_ratio>=-rate)).sum())
    low = int((~passed & (log_ratio<rate)).sum())
    return dict(tested=len(raw),passed=int(passed.sum()),zero_evalues=int((stored==0).sum()),
                closest_log_gap=float(np.abs(log_ratio).min()),minimum_raw=int(raw.min()),
                largest_raw=int(raw.max()),pass_by_one=high,miss_by_one=low)


def run(label):
    if check.task_cpus()!=1:
        raise ValueError("One numerical evaluator")
    dest = REC/"results"/label
    dest.mkdir()
    d = check.design.Dataset("qfo")
    model = check.canonical(d)
    jobs, = records("R810_parity",dataset="qfo")
    base = REC/"results/R809-native"
    if digest(base/"verified.json")!=model["native"]:
        raise ValueError("Different data source")
    summary = []
    for i in range(int(jobs["blocks"])):
        raw,sel,stored,norm = (np.load(base/f"block-{i}-{key}.npy",mmap_mode="r")
                                 for key in ("raw","pending","eval","norm"))
        r,c = np.nonzero(sel>=0)
        q = model["genes"][r]
        t = model["ids"][sel[r,c]]
        counts = margins(raw,model["lengths"][q],model["sizes"][t],stored,model["lengths"][t],norm)
        summary.append(dict(block=i,**counts))
    if (sum(s["tested"] for s in summary)!=int(jobs["proposals"]) or
            sum(s["passed"] for s in summary)!=int(jobs["positive"])):
        raise ValueError("Decision count changed")
    table(dest/"margins.tsv",summary)
    print(summary,flush=True)
    write(dest/"verified.json",dict(job=os.environ["SLURM_JOB_ID"],dataset="qfo",
          script=digest(__file__),reader=digest(check.__file__),native=model["native"],layout=model["primary"],
          files={"margins.tsv":digest(dest/"margins.tsv")}))


if __name__=="__main__":
    run(sys.argv[1])
