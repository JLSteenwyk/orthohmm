"""R471. Paired, exposed development and validation replays for R470 only."""
import os
import sys
from unittest.mock import patch
import numpy as np
import widen_screen as study
import widen_fragments as scoring
import simulate_joins as previous
from common import REC, digest, read, timed, write, task_cpus
from panel import rows
from report import table

sim = previous.sim
trial = sim.trial


def cases(stage,folder,row,expected):
    pre,arms,sp,lengths,h,truth = trial.simulated(row,stage,folder)
    root = folder/f"{row['condition']}_{row['seed']}"/"seq"
    hit,prior = sim.inputs(root,pre,sp,lengths)
    if any(not np.array_equal(a,b) for a,b in zip(h,trial.rec.evidence.leaders(sp,*prior))):
        raise ValueError("Nonidentical secondary search")
    db = previous.sequences(root,lengths)
    hits = [*prior,tuple(hit[k] for k in ("x","y","score"))]
    for mode,(primary,can,_,native) in arms.items():
        plan = trial.rec.RecoveryPlan.prepare(sp,pre,can,lengths,h,phylogenetic=mode=="phy")
        combined,_ = plan.recover(primary)
        if mode=="seq":
            g = sim.compact(trial.cores.separate_cores(combined,sp,h))
            calls = trial.closure(g,sp)
        else:
            g = sim.compact(combined)
            calls = np.sort(np.r_[native,trial.extra_pairs(len(g),primary,g,sp,np.arange(len(g)))])
        size,_,_,bits = sim.composition(g,sp)
        f = sim.model.features(sp,g,sim.admissible(g,pre,can,primary),bits,size,lengths,hit,prior)
        _,pairs = scoring.links(g,sp,f)
        res = scoring.score(db,sp,np.sort(pairs),task_cpus())
        key = (stage,row["condition"],int(row["seed"]),mode)
        control = expected.pop(key)
        baseline = trial.summary(calls,truth)
        for tag,options,_ in study.options(g,sp,f,hits,res):
            with patch.object(sim.model,"policies",lambda _:iter(options)):
                for r in sim.evaluate(mode,stage,row,calls,truth,g,sp,size,bits,f,baseline):
                    if tag=="control":
                        old = control.pop(r["experiment"])
                        for k in ("tp","fp","fn","joins","additions"):
                            if r[k]!=int(old[k]):
                                raise ValueError("R187c control changed")
                    yield r
        if control:
            raise ValueError("Control not replayed")


def run(dest):
    scoring.validate()
    src = REC/"results/R187c-dev"
    if digest(src/"cases.tsv")!=read(src/"verified.json")["files"]["cases.tsv"]:
        raise ValueError("R187c changed")
    expected = {}
    for r in rows(src/"cases.tsv"):
        if r["experiment"] in study.model.BASES:
            key = (r["stage"],r["condition"],int(r["seed"]),r["mode"])
            expected.setdefault(key,{})[r["experiment"]] = r
    if len(expected)!=203:
        raise ValueError("Wrong number of controls")
    dest.mkdir()
    data = []
    clock = {}
    for stage,folder,row in trial.sim_cases():
        if stage not in ("dev","validation"):
            raise ValueError("Exposed cases only")
        with timed(clock,f"{stage}_{row['condition']}_{row['seed']}"):
            data.extend(cases(stage,folder,row,expected))
    if expected or len(clock)!=105 or len(data)!=203*51:
        raise ValueError("Incomplete simulated panel")
    table(dest/"cases.tsv",data)
    write(dest/"verified.json",dict(dataset="dev",job=os.environ["SLURM_JOB_ID"],clock=clock,
          source=digest(__file__),policy=digest(study.model.__file__),screen=digest(study.__file__),
          scoring=digest(scoring.__file__),lib=digest(REC/"spaced1.so"),files={"cases.tsv":digest(dest/"cases.tsv")}))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1])
