"""R879. Run paired profile replays with archived scores, in fresh processes."""
from contextlib import ExitStack
import faulthandler
from pathlib import Path
import os
import re
import shutil
import subprocess
import sys
from unittest.mock import patch

import numpy as np

from common import HERE, REC, digest, read, task_cpus, write
import emission_pair
import profile_stages as stages
from report import table
import score_repeat as score
import stability
import stability_cohort as control
from tree_qa import resources


def order():
    return ("stock","direct","sentinel","sentinel","direct","stock",
            "direct","stock","sentinel","sentinel","stock","direct")


def direct(query,matrix,bg,gap_open=-12,gap_extend=-3):
    emission = np.take(matrix,query.flat_sequences,axis=0,mode="clip")
    emission[query.flat_sequences>=20] = 0
    close = max(gap_extend+1,-1)
    transitions = np.array([0,gap_open,gap_open,close,gap_extend,close,gap_extend],np.int32)
    return (emission,np.full(20,-1,np.int8),transitions,query.offsets.copy(),query.lengths.copy())


def signature():
    return {**stability.signatures(), **{k:digest(HERE/k) for k in (
        "PROFILE_ISOLATION.md","archived_profiles.py","stability_cohort.py",
        "R863_counts.tsv","R863_parts.tsv")}}


def trial(folder,method):
    faulthandler.enable()
    model = score.layout.parity.canonical(score.layout.parity.design.Dataset("qfo"))
    data = score.inputs(model)
    engine = score.layout.engine
    build = dict(stock=engine.build_profiles_batch,direct=direct,sentinel=emission_pair.proposed)[method]
    probe = stages.BlockCheck(data[-1],folder,True,None)
    outputs,blocks = [],[]
    with ExitStack() as stack:
        for obj,key,fn,stage in ((engine,"_score_block",engine._score_block,"block"),
                (engine,"build_profiles_batch",build,"profile"),(np,"take",np.take,"take"),
                (engine,"batch_viterbi_multipair_c",probe.score,"score")):
            stack.enter_context(patch.object(obj,key,probe.monitor(fn,stage)))
        for seq in range(2):
            probe.reset(seq)
            parts,row = score.trial(seq,data,1,folder)
            if probe.cursor!=len(probe.arrays["expected"]) or probe.part+1!=len(parts):
                raise ValueError("Missing archived score block")
            outputs.append(row)
            blocks.extend(parts)
            table(folder/"summary.tsv",outputs)
            table(folder/"steps.tsv",blocks)
            table(folder/"stages.tsv",probe.rows)
    stability.check_summary(outputs,blocks,probe.rows)
    write(folder/"verified.json",dict(method=method,inputs=signature(),numpy=np.__version__,
          archived=True,files={p.name:digest(p) for p in folder.glob("*.tsv")}))


def outcome(folder,method,code):
    log = folder/"attempt.log"
    text = log.read_text(errors="replace")
    cost = resources(text)
    signals = re.findall(r"Command terminated by signal (\d+)",text)
    signal = int(signals[0]) if signals else None
    record = folder/"verified.json"
    if code!=(signal or cost["status"]) or len(signals)>1 or (code==0)!=record.exists():
        raise ValueError("Unverified process result")
    last = re.findall(r"^block (\d+) (\d+)$",text,re.M)
    status = "error" if not signal else "signal"
    phase = observed = saved = "NA"
    if not code:
        data = read(record)
        if (len(last)!=104 or data["inputs"]!=signature() or data["method"]!=method or
                not data["archived"] or set(data["files"])!={"steps.tsv","summary.tsv","stages.tsv"} or
                any(digest(folder/k)!=v for k,v in data["files"].items())):
            raise ValueError("Unexpected child receipt")
        control.scalar_match(list(control.rows(folder/"summary.tsv")),list(control.rows(folder/"steps.tsv")))
        status = "verified"
        saved = digest(record)
    elif (folder/"event.json").exists():
        item = read(folder/"event.json")
        if not item["diff"] or last[-1]!=(str(item["repeat"]),str(item["part"])):
            raise ValueError("Unverified stopped trial")
        status = "changed"
        phase = item["phase"]+"_"+item["point"]
        observed = ",".join(item["diff"])
        saved = digest(folder/"event.json")
    elif (folder/"disagreement.json").exists():
        item = read(folder/"disagreement.json")
        status = "changed"
        phase = "score_"+item["stage"]
        observed = ",".join(item["changed"])
        saved = digest(folder/"disagreement.json")
    return dict(builder=method,returncode=code,classification=status,phase=phase,fields=observed,
                entered=len(last),signal=signal,anchor=saved,log=digest(log),**cost)


def run(label):
    if task_cpus()!=1 or shutil.disk_usage(REC).free<220*2**30:
        raise ValueError("Resources")
    root = REC/"results"/label
    root.mkdir()
    before = signature()
    write(root/"plan.json",dict(order=order(),files=before))
    items = []
    for i,method in enumerate(order()):
        if signature()!=before or shutil.disk_usage(REC).free<220*2**30:
            raise ValueError("Changed parent or free space")
        folder = root/f"part{i}"
        folder.mkdir()
        print(i,method,"begin",flush=True)
        with (folder/"attempt.log").open("x") as f:
            code = subprocess.call(["/usr/bin/time","-v",sys.executable,"-B",__file__,str(folder),method],
                                   stdout=f,stderr=f)
        row = dict(process=i,block=i//3,position=i%3,**outcome(folder,method,code))
        print(i,row,flush=True)
        items.append(row)
        table(root/"attempts.tsv",items)
    if signature()!=before:
        raise ValueError("Changed after execution")
    write(root/"verified.json",dict(job=os.environ["SLURM_JOB_ID"],dataset="qfo",inputs=before,
          files={k:digest(root/k) for k in ("attempts.tsv","plan.json")}))


if __name__=="__main__":
    if len(sys.argv)==2:
        run(sys.argv[1])
    else:
        trial(Path(sys.argv[1]),sys.argv[2])
