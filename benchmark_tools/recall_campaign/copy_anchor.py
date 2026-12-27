"""R811c. Positive control for the R816 scorer using only archived QfO products."""
import os
import sys

import numpy as np

import copy_responses as r
from common import REC, PHY, digest, timed, task_cpus, verify, write
from panel import rows
from report import table
from validation_register import records


def run(label):
    pins = verify()
    if task_cpus()!=1:
        raise ValueError("Scoring needs one core")
    dest = REC/"results"/label
    dest.mkdir()
    clock = {}
    with timed(clock,"existing_outputs"):
        d = r.dataset("qfo")
        data,original = r.old_joins(d)
        ref, = records("R222_ledger",experiment="R139")
        final,_,_ = r.controls.study.ep.parse(d,"phy",ref)
        raw,_,_,candidates,_,_,_ = r.controls.readback(d,"R661","R661")
        source = r.runner.HOME/"out"/PHY/r.runner.EXTRA
        extra,_,n = r.recover(d,candidates,final,rows(source))
        if (digest(source)!=ref["recovery"] or not np.array_equal(extra,original)
                or len(extra)!=int(ref["cross_family_pairs"]) or n!=int(ref["source_families"])):
            raise ValueError("Different sources of cross-family pairs")
        print("Recovered original",len(extra),"calls from",n,"whole sources",flush=True)
    with timed(clock,"original_scoring"):
        bundle = r.changes(d,"observed",data,extra,data,original)
        for name,items in bundle.items():
            table(dest/(name+".tsv"),items)
    write(dest/"verified.json",dict(job=os.environ["SLURM_JOB_ID"],dataset="qfo",
          script=digest(__file__),scorer=digest(r.__file__),pins=pins,clock=clock,
          files={p.name:digest(p) for p in dest.glob("*.tsv")}))


if __name__=="__main__":
    run(sys.argv[1])
