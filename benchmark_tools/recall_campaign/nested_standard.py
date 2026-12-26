"""R480. Match R479 on the development-exposed history roster."""
import os
import sys
from types import SimpleNamespace
import numpy as np

import internal_standard as replay
import nested_policy as selected
from common import HERE,REC,digest,timed,write,read,WORKING
from panel import rows
from partial_review import source
from report import table
from reference import contains


def run(dest):
    selected.model.policy.graph.validate()
    trial = replay.trial
    dest.mkdir()
    job, = rows(HERE/"R449_jobs.tsv")
    path = REC/"results/R449-standard"
    prev = source(path,job["sha256"])
    expected = replay.previous.expected_cases()
    if prev["code"]!=digest(replay.previous.__file__):
        raise ValueError("Unexpected control")
    clock,attempts,data = {},[],[]
    for stage,folder,row in trial.sim_cases():
        if stage not in ("dev","validation"):
            raise ValueError("No holdout tuning")
        name = f"{row['condition']}_{row['seed']}"
        key = stage,row["condition"],int(row["seed"])
        with timed(clock,stage+"_"+name):
            pre,arms,sp,lengths,h,truth = trial.simulated(row,stage,folder)
            status = read(folder/name/"phy.json")
            record = dict(stage=stage,condition=row["condition"],seed=row["seed"],status=status["status"])
            attempts.append(record)
            if "phy" not in arms:
                if key in expected or status["status"]=="complete" or not status["reason"]:
                    raise ValueError("Changed failure")
                continue
            phy,can,_,orig = arms["phy"]
            g,_ = trial.rec.RecoveryPlan.prepare(sp,pre,can,lengths,h,phylogenetic=True).recover(phy)
            native = np.sort(np.r_[orig,trial.extra_pairs(len(g),phy,g,sp,np.arange(len(g)))])
            before = trial.summary(native,truth)
            if tuple(before[k] for k in ("tp","fp","fn"))!=expected.pop(key):
                raise ValueError("R133 mismatch")
            with np.load(path/(stage+"_"+name+".npz")) as z:
                if any(not np.array_equal(z[k],v) for k,v in (("native",native),("sp",sp),("groups",g))):
                    raise ValueError("Changed R449 control")
            root = folder/name/"phy"
            checkpoint = root/"out"/WORKING/"high_sensitivity_checkpoint"
            ids = {v:i for i,v in enumerate((checkpoint/"gene_names.txt").read_text().splitlines())}
            tree = replay.model.cc.mapping(SimpleNamespace(sp=sp,ids=ids,out=root/"out",root=root))
            candidates,skipped = selected.model.infer(g,sp,tree,native,h)
            if skipped:
                raise ValueError("Uncovered groups")
            for label,keys in selected.proposals(candidates):
                after = trial.summary(np.sort(np.r_[native,keys]),truth)
                change = {"d_"+k:v-before[k] for k,v in after.items()}
                if change["d_tp"]+change["d_fp"]!=len(keys) or change["d_tp"]!=int(contains(truth,keys).sum()):
                    raise ValueError("Incorrect contribution")
                data.append(dict(**record,experiment=label,additions=len(keys),**after,**change))
    if len(data)!=98*83 or expected or len(attempts)!=105:
        raise ValueError("Incomplete panel")
    table(dest/"attempts.tsv",attempts)
    table(dest/"cases.tsv",data)
    write(dest/"verified.json",dict(dataset="dev",job=os.environ["SLURM_JOB_ID"],clock=clock,
          policy=digest(selected.__file__),method=digest(selected.model.__file__),code=digest(__file__),
          prior=job["sha256"],files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1])
