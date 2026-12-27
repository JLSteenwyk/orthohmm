"""R893. Bind each numerical record to the R891 challenge; never pool with stock."""
import os
import sys
from unittest.mock import patch

import numpy as np
import secondary_layout as layout
import lookup_challenge as trial
import lookup_worker as worker
from common import HERE, REC, digest, read, task_cpus, write
from report import table
from validation_register import records

p,engine = layout.parity,layout.engine


def exact(record):
    return int(record["tested"]==record["matching"] and
               not any(record[k] for k in ("choices","score_differences","evalue_differences",
                                           "lost","gained")) and record["passed"]==record["shared"])


def compare(path,before,standard):
    got = read(path)
    by_key = got["profiles"]
    changed = sum(a!=b for a,b in zip(standard,by_key))
    return dict(calls=len(by_key),expected=len(standard),profiles_differ=changed+abs(len(standard)-len(by_key)),
                state_equal=int(before==got["before"]==got["after"]),record=digest(path))


def control(model):
    q,db,_ = layout.material(model,np.arange(len(model["genes"])))
    state = worker.state(q,db,model["sizes"][model["ids"]])
    matrix = engine.get_matrix("BLOSUM62")
    freqs = engine.get_background_freqs("BLOSUM62")
    base,_,_ = p.design.verified("R809","native")
    expected,used = [],{}
    # Different from the reversed R854 workload. Recompute in actual production order.
    for i in range(5):
        pending = np.load(base/f"block-{i}-pending.npy",mmap_mode="r")
        offsets = np.r_[0,np.cumsum(np.count_nonzero(pending>=0,axis=1))]
        keys = []
        for a,b in engine._query_blocks(q,offsets,False):
            if offsets[a]==offsets[b]:
                continue
            if (a,b) not in used:
                start,end = q.offsets[a],q.offsets[b-1]+q.lengths[b-1]
                seq = layout.SpeciesSequences("queries",range(b-a),q.flat_sequences[start:end],
                                              q.offsets[a:b]-start,q.lengths[a:b])
                inputs = worker.signature(seq.flat_sequences,seq.lengths,seq.offsets,matrix)
                outputs = worker.signature(*engine.build_profiles_batch(seq,matrix,freqs))
                used[a,b] = dict(sequences=int(b-a),residues=int(end-start),inputs=inputs,outputs=outputs)
            keys.append(used[a,b])
        expected.append(keys)
    if state!=worker.state(q,db,model["sizes"][model["ids"]]):
        raise ValueError("Unstable control material")
    return state,expected


def run(label,partial=None):
    if task_cpus()!=1 or partial not in (None,"seq","phy"):
        raise ValueError("Wrong scope or CPU count")
    root = REC/"results/R892-qfo"
    dest = REC/"results"/label
    dest.mkdir()
    stamp = read(root/"observer.json")
    if (stamp["observer"]!=digest(trial.WORKER) or stamp["driver"]!=digest(trial.__file__)
            or stamp["stock"]!=digest(trial.stock.__file__) or stamp["worker"]!=digest(trial.observed.WORKER)
            or stamp["capture"]!=digest(trial.observed.EXE) or stamp["plan"]!=digest(trial.PIN)
            or any(digest(root/k.name)!=digest(k) for k in (trial.observed.WORKER,trial.observed.EXE))):
        raise ValueError("Changed challenge")
    receipt = None
    if not partial:
        folder,info,receipt = p.design.verified("R892","qfo")
        if folder!=root or str(info["job"])!=stamp["job"] or info["worker"]!=stamp["observer"]:
            raise ValueError("Challenge not complete")
    d = p.design.Dataset("qfo")
    model = p.canonical(d)
    state,control_rows = control(model)
    total,detail,phase = [],[],[]
    for mode in ([partial] if partial else ("seq","phy")):
        with patch.object(p.observer,"EXE",trial.WORKER):
            rows,entry = p.mode_check(root,mode,d,model)
        if len(rows)!=len(control_rows):
            raise ValueError("Different number of blocks")
        current = []
        for i,ref in enumerate(control_rows):
            path = root/mode/"trace"/f"lookup-{i}.json"
            current.append(dict(mode=mode,block=i,**compare(path,state,ref)))
        signatures = all(v["state_equal"] and not v["profiles_differ"] for v in current)
        entry.update(scores_exact=exact(entry),profiles_exact=int(signatures),
                     complete_pair=int(not partial))
        print(entry,flush=True)
        total.append(entry)
        detail.extend(rows)
        phase.extend(current)
    for key,rows in (("parity",total),("blocks",detail),("stages",phase)):
        table(dest/(key+".tsv"),rows)
    write(dest/"verified.json",dict(job=os.environ["SLURM_JOB_ID"],dataset="qfo",driver=digest(__file__),
            receipt=receipt,observer=stamp,scope=partial or "both",reference=model["native"],
            files={k.name:digest(k) for k in dest.glob("*.tsv")}))


if __name__=="__main__":
    run(*sys.argv[1:])
