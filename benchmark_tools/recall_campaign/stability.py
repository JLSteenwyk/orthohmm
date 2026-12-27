"""R861: paired independent process checks of the original and alternative builders."""
from contextlib import ExitStack
import faulthandler
import os
import shutil
import sys
from unittest.mock import patch

import numpy as np

from common import HERE,REC,digest,task_cpus,write
from report import table
import emission_pair
import profile_stages as stages
import score_repeat as score

PROTOCOL = HERE/"PROFILE_STABILITY.md"
BUILD = ("release","small","shuffle","moderate")
ORDER = ("stock","sentinel")


def plan():
    for p,tag in enumerate(BUILD+BUILD[::-1]):
        for n in (0,1):
            builder = ORDER[(p+n)%2]
            yield dict(run="R861"+chr(ord("a")+2*p+n),pair=p,slot=n,build=tag,builder=builder)


def signatures():
    return {p.name:digest(p) for p in (PROTOCOL,HERE/"stability.py",HERE/"emission_pair.py",
            HERE/"emission_trials.py",HERE/"profile_stages.py",HERE/"score_repeat.py",
            HERE/"secondary_layout.py",HERE/"R846_checks.tsv",HERE/"R809_blocks.tsv",
            HERE/"R810_parity.tsv")}


def check_summary(rows,steps,observations):
    expected = score.records("R846_checks",layout="reverse",start="0")[0]
    if (len(rows)!=2 or len(steps)!=104 or len(observations)!=2*52*8 or
            len({r["evalue"] for r in rows})!=1):
        raise ValueError("Incomplete observation")
    for rep,r in enumerate(rows):
        if (r["repeat"]!=rep or r["tested"]!=int(expected["tested"]) or r["steps"]!=52
                or r["significant"]!=119726 or r["norm"]!=expected["norm"]):
            raise ValueError("Wrong normalization, gate or count")
        for k in range(52):
            ref = steps[k]
            cur = steps[rep*52+k]
            if cur!=dict(ref,repeat=rep) or int(cur["step"])!=k:
                raise ValueError("Different raw score block")
            j = (rep*52+k)*8
            witness = [(o["repeat"],o["part"],o["phase"],o["point"]) for o in observations[j:j+8]]
            if witness!=[(rep,k,s,t) for s,t in (
                  ("block","begin"),("profile","begin"),("take","begin"),("take","end"),
                  ("profile","end"),("score","begin"),("score","end"),("block","end"))]:
                raise ValueError("Incomplete bracketing")


def run(label):
    faulthandler.enable()
    arm, = (row for row in plan() if label==row["run"]+"-"+row["build"])
    if task_cpus()!=4 or shutil.disk_usage(REC).free<220*2**30:
        raise ValueError("Insufficient resources")
    dest = REC/"results"/label
    dest.mkdir()
    kernel,conf = score.configure(arm["build"],dest)
    meta = dict(dataset=arm["build"],job=os.environ["SLURM_JOB_ID"],numpy=np.__version__,
                inputs=signatures(),**arm,**conf)
    write(dest/"start.json",meta)
    model = score.layout.parity.canonical(score.layout.parity.design.Dataset("qfo"))
    data = score.inputs(model)
    engine = score.layout.engine
    profile = engine.build_profiles_batch if arm["builder"]=="stock" else emission_pair.proposed
    probe = stages.BlockCheck(data[-1],dest,False,engine.batch_viterbi_multipair_c)
    outputs,blocks = [],[]
    with ExitStack() as stack:
        stack.enter_context(patch.object(score.viterbi,"_c_hmm_lib",kernel))
        for obj,key,fn,stage in ((engine,"_score_block",engine._score_block,"block"),
                (engine,"build_profiles_batch",profile,"profile"),(np,"take",np.take,"take"),
                (engine,"batch_viterbi_multipair_c",probe.score,"score")):
            stack.enter_context(patch.object(obj,key,probe.monitor(fn,stage)))
        for seq in range(2):
            probe.reset(seq)
            parts,row = score.trial(seq,data,4,dest)
            outputs.append(row)
            blocks.extend(parts)
            table(dest/"summary.tsv",outputs)
            table(dest/"steps.tsv",blocks)
            table(dest/"stages.tsv",probe.rows)
    check_summary(outputs,blocks,probe.rows)
    if signatures()!=meta["inputs"]:
        raise ValueError("Experiment code changed")
    write(dest/"verified.json",dict(**meta,anchor=model["native"],matrix=model["primary"],
          files={p.name:digest(p) for p in dest.iterdir() if p.suffix!=".so"}))


if __name__=="__main__":
    run(sys.argv[1])
