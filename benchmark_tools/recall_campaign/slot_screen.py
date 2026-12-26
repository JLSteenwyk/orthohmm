"""R324. Native-pair transfer first. This screen cannot certify an orthogroup method."""
import os
import sys
import time

import numpy as np
import slot_assignment as proposal
from common import REC,digest,read,timed,write
from reference import Dataset,contains
from scores import Outcome
from report import table
from screen_inparalogs import addition
from screen_islands import controls


def rules(g,selection):
    keys = selection["keys"]
    x,y = np.divmod(keys,len(g))
    same = g[x]==g[y]
    small = np.bincount(g)[g]==1
    scopes = dict(inside=same,free=small[x]&small[y],all=np.ones(len(keys),bool))
    margin = selection["reciprocal"]
    evidence = dict(any=scopes["all"],close=selection["fraction"]>=.85,
                    reciprocal=margin>0,distinct=margin>=.05)
    a,b,_ = selection["tracks"][:,0,:].T
    support = dict(neutral=scopes["all"],outgroup=(a>0)&(b==0))
    for name,values in zip(proposal.MODELS,selection["margin"].T,strict=True):
        for cut in (0.,.05,.15,.30):
            valid = values>=cut if cut else values>proposal.FLOOR
            for channel,use in evidence.items():
                for condition,gate in support.items():
                    filtered = valid&use&gate
                    for scope,window in scopes.items():
                        label = f"{name}_{cut}_{channel}_{condition}_{scope}"
                        yield label,keys[filtered&window],int((filtered&window&~same).sum())


def evaluate(d,g,selection,old,prior):
    native = [Outcome(r,pairs=prior) for r in d.refs]
    results,summary = [],[]
    for index,(label,keys,bridges) in enumerate(rules(g,selection)):
        begin = time.monotonic(),time.process_time()
        if len(keys) and (np.any(np.diff(keys)<=0) or np.any(contains(prior,keys))):
            raise ValueError("Repeated or unsorted pairs")
        scores = []
        for r,before,control in zip(d.refs,native,old,strict=True):
            trial = addition(r,before,keys)
            if index in (2,98):
                test = Outcome(r,pairs=np.union1d(prior,keys))
                if not np.array_equal(test.pred,trial.pred) or trial.fp!=test.fp:
                    raise ValueError("Control disagrees")
            diff = trial.change(before)
            if diff["lost_tp"] or diff["removed_fp"]:
                raise ValueError("Not an additive intervention")
            scores.append([diff["delta_"+k] for k in ("precision","recall","f1")])
            results.append(dict(experiment=label,mode="phy",endpoint=r.name,**trial.summary,
                  **trial.change(control),**{"vs_selected_"+k:v for k,v in diff.items()},
                  added=len(keys),cross_root=bridges,native=len(keys)+len(prior)))
        a = np.array(scores)
        summary.append(dict(experiment=label,contribution=a[:,2].sum()/5,protected=a.min()>=0,
                 min_dp=a[:,0].min(),min_dr=a[:,1].min(),min_df=a[:,2].min(),added=len(keys),
                 cross_root=bridges,wall_s=time.monotonic()-begin[0],cpu_s=time.process_time()-begin[1]))
    if len(summary)!=192 or len({r["experiment"] for r in summary})!=len(summary):
        raise ValueError("Unexpected grid")
    return results,summary


def run(dataset,dest):
    proposal.graph.validate()
    dest.mkdir()
    clock = {}
    with timed(clock,"load"):
        d = Dataset(dataset)
        prior = proposal.graph.cache(d,"R135","phy")
        path = REC/f"results/R321-{dataset}/verified.json"
        if read(path)["driver"]!=digest(proposal.__file__):
            raise ValueError("Changed assignment")
        selection = proposal.graph.cache(d,"R321","selection")
        before = controls(d)[-1]["phy"]
    with timed(clock,"score"):
        data,summary = evaluate(d,prior["groups"],selection,before,prior["keys"])
        table(dest/"scores.tsv",data)
        table(dest/"summary.tsv",summary)
    write(dest/"verified.json",dict(job=os.environ["SLURM_JOB_ID"],dataset=dataset,clock=clock,
          source=digest(__file__),selection=digest(path),
          files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
