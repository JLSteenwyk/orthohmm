"""R354. Untuned R338 challenger veto with fresh paired R138 CLI controls."""
import os
import sys
from unittest.mock import patch

import rival_stress as decision
import rival_panel as panel
from common import REC,digest,task_cpus,timed,write
from report import table
import sim_cli
from stress_cli import classify_failure,validate


def shard(rows,index):
    if index not in range(4) or len(rows)!=20:
        raise ValueError("Wrong panel size or shard")
    return [r for j,r in enumerate(rows) if (j//2+j%2*2)%4==index]


def run(taxa,index,sha,label):
    if task_cpus()!=4 or decision.RULE!=panel.RULE:
        raise ValueError("Resources or rule")
    cores = sim_cli.sim.pin_cores(4)
    build = validate()
    lock = decision.lock()
    data = panel.checked(taxa,sha)
    subset = shard(data,index)
    tag = f"n{taxa}p{index}"
    stage = panel.design(taxa)[0].name
    dest = REC/f"results/{label}-{tag}"
    dest.mkdir()
    job = os.environ["SLURM_JOB_ID"]
    write(dest/"inputs.json",dict(job=job,shard=tag,cpus=cores,receipt=sha,policy=lock,
          driver=digest(__file__),generation=panel.lock()))
    fallback = sim_cli.sim.failure
    scores,attempts,clock = [],[],{}
    with patch.object(sim_cli.sim,"failure",lambda status,log:classify_failure(status,log,fallback)):
        for row in subset:
            prepared = sim_cli.case_inputs(row,stage)
            key = prepared[0]
            root = dest/key
            identity = dict(stage=stage,condition=row["condition"],seed=row["seed"])
            with timed(clock,"phy_"+key):
                ctl = sim_cli.run_arm(root,"phy",prepared,build)
                attempts.append(dict(**identity,**ctl,truth=row["truth_sha256"],
                                log=digest(root/"native.log"),audit=digest(root/"audit.json")
                                if ctl["status"]=="complete" else None))
                write(root/"status.json",attempts[-1])
            if ctl["status"]!="complete":
                print(key,ctl["status"],flush=True)
                continue
            with timed(clock,"addition_"+key):
                output = decision.predict(root,dest/("overlay_"+key))
            with timed(clock,"score_"+key):
                scores.append(dict(**identity,**decision.score(output,prepared,ctl)))
            print(key,"verified",flush=True)
    if (len(attempts)!=5 or len(scores)!=sum(a["status"]=="complete" for a in attempts)
        or build!=validate() or lock!=decision.lock() or data!=panel.checked(taxa,sha)):
        raise ValueError("Changed inputs or missing comparisons")
    table(dest/"attempts.tsv",attempts)
    if scores:
        table(dest/"scores.tsv",scores)
    write(dest/"verified.json",dict(dataset=tag,job=job,clock=clock,
          files={p.name:digest(p) for p in dest.iterdir() if p.is_file()}))


if __name__=="__main__":
    run(int(sys.argv[1]),int(sys.argv[2]),*sys.argv[3:])
