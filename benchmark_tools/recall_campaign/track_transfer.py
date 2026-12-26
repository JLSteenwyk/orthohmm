"""R382. Fresh production controls and one fixed, independently verified overlay."""
import os
import sys
from unittest.mock import patch

import numpy as np
import track_identity as chosen
import track_replication as design
from common import REC,PHY,digest,task_cpus,timed,write
from panel import rows
from partial_review import source
from report import table
from stress_cli import validate,classify_failure
import sim_cli

previous = chosen.trial.verify.decision
CHOICE = chosen.trial.CHOICE


def lock():
    _,identity = chosen.policy()
    job = []
    for cohort,n in (("exposed",60),("ob",1),("three",1),("qfo",1)):
        root = REC/f"results/R383-{cohort}"
        audit = source(root)
        if (audit["code"]!=digest(chosen.__file__) or audit["choice"]!=identity or audit["dataset"]!=cohort
            or len(list(rows(root/"identity.tsv")))!=n):
            raise ValueError("R383 mismatch")
        job.append(digest(root/"verified.json"))
    if CHOICE!=design.CHOICE:
        raise ValueError("Protocol")
    return dict(rule=CHOICE,prior=identity,receipts=job,selection=design.lock(),source=digest(__file__))


def prediction(root,dest):
    # Reuse the proven R338 proposal construction and independent native I/O.
    def filter_joins(g,sp,db,items):
        cpu = task_cpus()
        ids = {gene:i for i,gene in enumerate(db.ids)}
        native = previous.native_pairs(root/"out"/PHY/"orthohmm_pairwise_orthologs.tsv",ids,sp)
        pool,slots,more,_ = previous.selected.method.nominees(db,sp,items,cpu,widths=(5,))
        scored = np.union1d(pool,more[5])
        z = previous.selected.probe.rescore(db,sp,scored,cpu) if len(scored) else {}
        _,extra,count,old_veto = previous.decide(g,sp,items,z)
        new,add,meta = chosen.refine(db,g,sp,extra,native,z,cpu)
        return new,add,dict(**meta,pool=len(pool),initial_slots=slots,initial_scored=2*len(scored),
                             initial_joins=count,initial_veto=old_veto)

    with patch.object(previous,"search",filter_joins):
        return previous.predict(root,dest)


def split(cases,i):
    if i not in (0,1) or len(cases)!=20:
        raise ValueError("Wrong cohort")
    return [v for j,v in enumerate(cases) if (j//2+j%2)%2==i]


def key(size,block,shard):
    return f"n{size}b{block}p{shard}"


def run(label,size,block,shard,sha):
    if task_cpus()!=4:
        raise ValueError("Four cores required")
    cores = sim_cli.sim.pin_cores(4)
    build = validate()
    signature = lock()
    data = design.checked(size,block,sha)
    tag = key(size,block,shard)
    stage = design.design(size,block)[0].name
    dest = REC/f"results/{label}-{tag}"
    dest.mkdir()
    job = os.environ["SLURM_JOB_ID"]
    write(dest/"inputs.json",dict(job=job,tag=tag,cores=cores,receipt=sha,policy=signature))
    fallback = sim_cli.sim.failure
    scores,attempts,clock = [],[],{}
    with patch.object(sim_cli.sim,"failure",lambda code,log:classify_failure(code,log,fallback)):
        for row in split(data,shard):
            prepared = sim_cli.case_inputs(row,stage)
            case = prepared[0]
            root = dest/case
            info = dict(stage=f"track{size}",block=block,condition=row["condition"],seed=row["seed"])
            with timed(clock,"phy_"+case):
                ctl = sim_cli.run_arm(root,"phy",prepared,build)
                attempts.append(dict(**info,**ctl,truth=row["truth_sha256"],log=digest(root/"native.log"),
                         audit=digest(root/"audit.json") if ctl["status"]=="complete" else None))
                write(root/"status.json",attempts[-1])
            if ctl["status"]!="complete":
                print(case,ctl["status"],flush=True)
                continue
            with timed(clock,"addition_"+case):
                output = prediction(root,dest/("overlay_"+case))
            with timed(clock,"score_"+case):
                scores.append(dict(**info,**previous.score(output,prepared,ctl)))
            print(case,"verified",flush=True)
    if (len(attempts)!=10 or len(scores)!=sum(a["status"]=="complete" for a in attempts)
        or build!=validate() or lock()!=signature or data!=design.checked(size,block,sha)):
        raise ValueError("Input drift or missing cases")
    table(dest/"attempts.tsv",attempts)
    if scores:
        table(dest/"scores.tsv",scores)
    write(dest/"verified.json",dict(dataset=tag,job=job,clock=clock,
          files={p.name:digest(p) for p in dest.iterdir() if p.is_file()}))


if __name__=="__main__":
    run(sys.argv[1],*map(int,sys.argv[2:5]),sys.argv[5])
