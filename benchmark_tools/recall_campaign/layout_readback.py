"""R848: check archived disagreements against fresh read-only reference arrays."""
import os
import sys

import numpy as np

from common import REC,digest,read,task_cpus,write
from layout_reference import originals
from report import table
import stock_parity as p
from validation_register import records


def compare(archive,model,raw):
    i,j = archive["row"],archive["col"]
    if (i.ndim!=1 or i.shape!=j.shape or i.min()<0 or j.min()<0
            or len(set(zip(i,j)))!=len(i) or np.any(model["choice"][i,j]<0)):
        raise ValueError("Non-unique, missing or invalid archived proposals")
    expected = model["values"][i,j]
    if not np.array_equal(raw[i,j],archive["old"]):
        raise ValueError("Archive disagrees with integer reference")
    return dict(compared=len(i),raw_diff=int((raw[i,j]!=archive["new"]).sum()),
                norm_diff=int((model["norm"][i,j]!=archive["norm"]).sum()),
                eval_diff=int((expected!=archive["evalues"]).sum()),
                passed=int((expected<1e-4).sum()),now=int((archive["evalues"]<1e-4).sum()),
                threshold_diff=int(((expected<1e-4)!=(archive["evalues"]<1e-4)).sum()),
                smallest=float(expected.min()),largest=float(expected.max()))


def run(label):
    if task_cpus()!=1:
        raise ValueError("Expected one reader")
    dest = REC/"results"/label
    dest.mkdir()
    folder,ticket,receipt = p.design.verified("R845","reverse")
    suspect = folder/"mismatch-68.npz"
    if ticket["files"][suspect.name]!=digest(suspect):
        raise ValueError("Unknown archive")
    model = p.canonical(p.design.Dataset("qfo"))
    raw = originals(model)
    with np.load(suspect) as data:
        row = compare(data,model,raw)
    probe = REC/"results"/"R847-reverse"
    mismatch = probe/"deviation-0.npz"
    report = probe/"pass-0.json"
    if (digest(mismatch)!="85a870f427161debc4584de7c7cdd121e71e316d24ac43f37c60bffb81f5d4f8"
            or digest(report)!="b6f50f9adb423860a934e3365b2bb9eb6e5f281be25438ad6bc4dad9c596a1ca"):
        raise ValueError("Deviation records changed")
    receipt2 = read(report)
    control, = records("R846_checks",layout="reverse",start="0")
    with np.load(mismatch) as bundle:
        prior,scale = bundle["prior"],bundle["scale"]
        if (p.sha(scale)!=control["scale"] or p.sha(scale)!=receipt2["initial"]
                or p.sha(prior)!=receipt2["before"]["hashes"]["scale"]
                or p.sha(bundle["norm"])!=control["norm"] or p.sha(bundle["scored"])!=control["norm"]
                or p.sha(bundle["raw"])!=control["raw"]
                or not np.array_equal(bundle["suspect"],prior!=scale)):
            raise ValueError("Trace did not reproduce")
        row.update(tested_scale=len(scale),diff_scale=int((scale!=prior).sum()),
                   prior_zero=int((prior==0).sum()),fresh_zero=int((scale==0).sum()))
    print(row,flush=True)
    table(dest/"checks.tsv",[row])
    write(dest/"verified.json",dict(dataset="qfo",job=os.environ["SLURM_JOB_ID"],script=digest(__file__),
          input=receipt,trace=digest(report),deviation=digest(mismatch),
          anchor=model["native"],files={"checks.tsv":digest(dest/"checks.tsv")}))


if __name__=="__main__":
    run(sys.argv[1])
