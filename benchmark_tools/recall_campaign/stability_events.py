"""R873. Reconstruct held scores from frozen inputs for every archived paired disagreement."""
import os
import shutil
import sys
import zlib

import numpy as np

from common import HERE, REC, digest, read, task_cpus, write
from panel import rows
from report import table
from validation_register import records


def compare(original,observed,issued,values):
    if (original.shape!=observed.shape or observed.dtype!=original.dtype or
            issued.shape!=values.shape or original.dtype.kind not in "fi"):
        raise ValueError("Changed dimensions")
    # Only the queried/candidate cells have corresponding score observations.
    changes = original!=observed
    if original.ndim==1 and len(original)==int(issued.sum()):
        mask = np.zeros_like(issued)
        mask[issued] = changes
    elif original.shape==issued.shape:
        mask = changes
    else:
        raise ValueError("Wrong reference size")
    if not mask.any():
        raise ValueError("Undetected change")
    chosen = observed[changes]
    return dict(entries=int(mask.sum()), queries=int(mask.any(axis=1).sum()),
                scored=int((issued & mask).sum()), significant=int((issued & mask & (values<1.e-4)).sum()),
                changed_to_zero=int((chosen==0).sum()), nonfinite=int((~np.isfinite(chosen)).sum()))


def reference():
    import score_repeat as plan
    trace = plan.layout.parity
    model = trace.canonical(trace.design.Dataset("qfo"))
    _,_,_,arrays = plan.inputs(model)
    active = arrays["pending"]>=0
    control, = records("R863_counts")
    for name,key in (("expected","raw"),("values","evalue"),("norm","norm")):
        a = arrays[name]
        if trace.sha(a if a.ndim==1 else a[active])!=control[key]:
            raise ValueError("Not the scalar reference")
    return arrays


def check(attempt,ref):
    run = attempt["run"]
    folder = REC/"results"/(run+"-"+attempt["build"])
    info = folder/"event.json"
    if attempt["event"]=="NA" or not info.exists():
        return []
    observed = read(info)
    summary = {k:zlib.crc32(a) for k,a in ref.items()}
    if (digest(info)!=attempt["event"] or summary!=observed["original"] or
            observed["phase"]+"_"+observed["point"]!=attempt["stage"]
            or sorted(observed["diff"])!=sorted(attempt["changed"].split(","))):
        raise ValueError("Inconsistent event or inputs")
    calls = list(rows(folder/"stages.tsv"))
    prior,current = calls[-2:]
    for record,stage in ((prior,"original"),(current,"current")):
        if any(int(record[k])!=v for k,v in observed[stage].items()):
            raise ValueError("Unconfirmed stage")
    out = []
    for field in observed["diff"]:
        file = folder/(field+".npy")
        saved = np.load(file,allow_pickle=False)
        if zlib.crc32(saved)!=observed["current"][field]:
            raise ValueError("Different event")
        out.append(dict(run=run,build=attempt["build"],builder=attempt["builder"],
                        job=attempt["job"],repeat=current["repeat"],part=current["part"],
                        previous=prior["phase"]+"_"+prior["point"],observed=attempt["stage"],
                        field=field,**compare(ref[field],saved,ref["pending"]>=0,ref["values"]),
                        event=attempt["event"],saved=digest(file)))
    return out


def run(label):
    if task_cpus()!=1 or shutil.disk_usage(REC).free<220*2**30:
        raise ValueError("Resources")
    out = REC/"results"/label
    out.mkdir()
    observed = records("R862_attempts")
    if len(observed)!=16 or len({r["job"] for r in observed})!=16:
        raise ValueError("Incomplete paired checks")
    ref = reference()
    events,attempts = [],[]
    for data in observed:
        detail = check(data,ref)
        if not data["stage"].startswith("score_") and data["event"]!="NA" and not detail:
            raise ValueError("Missing saved reference")
        attempts.append(dict(run=data["run"],job=data["job"],status=data["status"],
                             saved_fields=len(detail),log=data["log"]))
        events.extend(detail)
    table(out/"attempts.tsv",attempts)
    table(out/"events.tsv",events)
    write(out/"verified.json",dict(dataset="qfo",job=os.environ["SLURM_JOB_ID"],
          driver=digest(__file__),cohort=digest(HERE/"R862_attempts.tsv"),
          anchor=digest(HERE/"R863_counts.tsv"),files={p.name:digest(p) for p in out.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1])
