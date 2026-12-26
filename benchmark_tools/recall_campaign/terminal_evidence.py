"""R311. Terminal-aware realignment on exposed paired observations only."""
import os
import sys

import numpy as np
from numba import set_num_threads

import terminal_model as model
import fragment_inputs as source
from simulate_consensus import data
from common import REC,digest,write,timed,task_cpus
from report import table


def one(db,g,sp,h,cpu,clock,bank=None):
    if bank is None:
        with timed(clock,"profiles"):
            bank = model.profile_data(g,sp,db)
    profiles,emissions = bank
    with timed(clock,"nominate"):
        proposed = model.candidates(g,sp,db,profiles,h)
    info,counts = model.score(proposed,profiles,emissions,db,g,sp,cpu,clock)
    counts.update(genes=len(sp),models=len(profiles["source"]),word_candidates=int((proposed["words"]>0).sum()),
          leader_candidates=int((proposed["leader"]>0).sum()),disjoint=int((~info["overlap"]).sum()),
          reverse=int((info["reverse_e"]<1e-4).sum()))
    return info,counts


def run(dest):
    source.validate()
    cpu = task_cpus()
    set_num_threads(cpu)
    dest.mkdir()
    clock,summary,per_run = {},[],{}
    for root,inputs,mask in source.cases():
        for context,prepared in inputs.items():
            with timed(clock,root.name+"_"+context):
                base,names,sp,lengths,h,arms,_,_ = source.observation(root,prepared,context)
                db = data(names,base)
                if not np.array_equal(db.lengths,lengths):
                    raise ValueError("Database changed")
                for mode,(g,keys) in arms.items():
                    key = f"{root.name}_{context}_{mode}"
                    per_run[key] = {}
                    features,counts = one(db,g,sp,h,cpu,per_run[key])
                    np.savez_compressed(dest/(key+".npz"),**features)
                    summary.append(dict(case=root.name,context=context,mode=mode,**counts))
    if len(summary)!=78:
        raise ValueError("Missing R304 arms")
    table(dest/"counts.tsv",summary)
    write(dest/"timings.json",per_run)
    write(dest/"verified.json",dict(job=os.environ["SLURM_JOB_ID"],dataset="dev",clock=clock,
        method=digest(model.__file__),driver=digest(__file__),inputs=digest(source.__file__),
        files={f.name:digest(f) for f in dest.iterdir()}))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1])
