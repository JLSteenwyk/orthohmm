"""R868. Necessary closure properties on the positives each method already calls."""
import os
from pathlib import Path
import shutil
import sys
from unittest.mock import patch

from common import HERE, REC, digest, frozen, task_cpus, write
import direct_qfo as direct
import group_constraints as plan
from raw_rerun import tasks
import raw_score
from report import table
from standalone_check import stamp
from validation_register import records


def counts(ref, owners, called):
    observed = {q for q in ref if called(*q)}
    if plan.cross(observed,owners)!=observed:
        raise ValueError("Unexpected within-species call")
    truth = {p for p,good in ref.items() if good}
    tp = truth & observed
    must = plan.forced(tp,plan.cross(ref,owners))
    extra = must-observed
    errors = must-truth
    return dict(tp=len(tp),fp=len(observed-tp),fn=len(truth-tp),
                forced_fp=len(errors),already_called_fp=len(errors & observed),
                omitted_negative=len(extra-truth),omitted_positive=len(extra & truth),
                cross_tp_signature=stamp(sorted(tp)),closure_signature=stamp(sorted(must)))


def mode(study,name,arm,source):
    original = direct.tree_counts
    detail = {}
    mapping = {id(r):k for k,r in study.qfo.sets.items()}
    def compare(units,called):
        endpoint = mapping[id(units)]
        if endpoint in detail:
            raise ValueError("Unit scored twice")
        data = original(units,called)
        checks = []
        for (unit,labels), row in zip(sorted(units.items()),data,strict=True):
            c = counts(labels,study.qfo.sp,called)
            if tuple(c[m] for m in raw_score.RAW)!=row[:3]:
                raise ValueError("Changed tree counters")
            if name=="OrthoHMM2-Seq" and (c["omitted_positive"] or c["omitted_negative"]):
                raise ValueError("Not disjoint despite complete Seq membership")
            checks.append(dict(configuration=name,arm=arm,endpoint=endpoint,unit=unit,**c))
        detail[endpoint] = checks
        return data
    with patch.object(direct,"tree_counts",compare):
        scores = study.read(name,arm,Path(source))
    if len(scores)!=3 or set(detail)!=set(direct.ENDS):
        raise ValueError("Wrong tree panel")
    for r in scores:
        prior, = records("R827_scores",study="qfo",configuration=name,arm=arm,endpoint=r["endpoint"])
        if any(str(v)!=prior[k] for k,v in r.items()):
            raise ValueError("Unmatched independent readback")
    return [r for k in direct.ENDS for r in detail[k]]


def run(label):
    if task_cpus()!=1 or shutil.disk_usage(REC).free<220*2**30:
        raise ValueError("Resources")
    out = REC/"results"/label
    out.mkdir()
    data = raw_score.Study("qfo",frozen("qfo","seq")/"input",plan.roots()["qfo"])
    trials = list(tasks("qfo"))
    if len(trials)!=12 or len({(k,t) for k,t,_ in trials})!=12:
        raise ValueError("Wrong panel")
    obs = []
    for name,arm,where in trials:
        obs.extend(mode(data,name,arm,where))
        print(name,arm,len(obs),flush=True)
        table(out/"outputs.tsv",obs)
    if len(obs)!=228:
        raise ValueError("Missing reference unit")
    write(out/"verified.json",dict(dataset="qfo",job=os.environ["SLURM_JOB_ID"],
          inputs=data.input_sha,reference=stamp(data.manifest),
          protocol=digest(HERE/"GROUP_CONSTRAINTS.md"),driver=digest(__file__),
          labels=digest(HERE/"R827_scores.tsv"),plan=digest(plan.__file__),
          files={"outputs.tsv":digest(out/"outputs.tsv")}))


if __name__=="__main__":
    run(sys.argv[1])
