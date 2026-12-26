"""R329. Fixed internal projections from species-split-specific copy assignments."""
import os
import sys

import numpy as np

import copy_slots as proposal
from common import REC, digest, read, timed, write
from reference import Dataset, contains
from report import table
from scores import Outcome
from screen_combine import cache
from screen_inparalogs import addition
from screen_islands import controls


def supported(z):
    same,opp,_ = z["tracks"][:,0,:].T
    block = z["block"]
    positive = np.bincount(block,weights=same)>0
    opposition = np.bincount(block,weights=opp)>0
    return (positive&~opposition)[block]


def rules(z):
    corroborated = supported(z)
    mutual = z["reciprocal"]>0
    all_pairs = np.ones(len(mutual),bool)
    for model,margin in zip(("max","balanced"),z["margin"].T,strict=True):
        for cut in (0.,.05,.15):
            accepted = margin>=cut if cut else margin>proposal.model.FLOOR
            for k in (1,2):
                valid = accepted&((z["size"]==1)|(z["witness"]>=k))
                for channel,subset in (("direct",z["direct"]),("expand",all_pairs)):
                    for arm,use in (("none",all_pairs),("anchor",mutual),
                                    ("pre",corroborated),("both",mutual&corroborated)):
                        yield f"{model}_{cut}_{k}_{channel}_{arm}",valid&subset&use


def evaluate(d,prior,z):
    keys = z["keys"]
    a,b = np.divmod(keys,len(d.sp))
    root,calls = prior["groups"],prior["keys"]
    if (not np.all(np.diff(keys)>0) or np.any(contains(calls,keys)) or
           np.any(root[a]!=root[b]) or np.any(d.sp[a]==d.sp[b])):
        raise ValueError("Not disjoint internal projections")
    frozen = controls(d)[-1]["phy"]
    old = [Outcome(r,pairs=calls) for r in d.refs]
    outputs,summary = [],[]
    separate = [("bilateral",z["direct"]),("inherited",~z["direct"])]
    from itertools import chain
    for i,(name,accept) in enumerate(chain(separate,rules(z))):
        new = keys[accept]
        records,changes = [],[]
        for r,previous,initial in zip(d.refs,old,frozen,strict=True):
            result = addition(r,previous,new)
            diff = result.change(previous)
            if diff["lost_tp"] or diff["removed_fp"]:
                raise ValueError("Non-additive treatment")
            outputs.append(dict(experiment=name,mode="phy",endpoint=r.name,
                       **result.summary,**result.change(initial),
                       **{"vs_selected_"+k:v for k,v in diff.items()},native=len(calls)+len(new)))
            records.append(result)
            changes.append([diff["delta_"+k] for k in ("precision","recall","f1")])
        x = np.array(changes)
        effect = x[:,2].sum()/5
        protected = x.min()>=0
        advance = i>=2 and protected and effect>=.002
        if i in (0,1,2,97) or advance:
            full = np.union1d(calls,new)
            for r,res in zip(d.refs,records,strict=True):
                check = Outcome(r,pairs=full)
                if check.fp!=res.fp or not np.array_equal(check.pred,res.pred):
                    raise ValueError("Explicit pair verification failed")
        summary.append(dict(experiment=name,contribution=effect,protected=protected,
              min_dp=x[:,0].min(),min_dr=x[:,1].min(),min_df=x[:,2].min(),added=len(new),
              inherited=int((~z["direct"][accept]).sum()),advances=advance))
    if len({r["experiment"] for r in summary})!=98:
        raise ValueError("Grid discrepancy")
    return outputs,summary


def run(name,dest):
    proposal.model.graph.validate()
    dest.mkdir()
    clock = {}
    with timed(clock,"inputs"):
        d = Dataset(name)
        source = REC/f"results/R328-{name}/verified.json"
        meta = read(source)
        if meta["script"]!=digest(proposal.__file__) or meta["model"]!=digest(proposal.model.__file__):
            raise ValueError("Stale implementation")
        prior = cache(d,"R135","phy")
        z = cache(d,"R328","teams")
    with timed(clock,"score"):
        outputs,summary = evaluate(d,prior,z)
        table(dest/"summary.tsv",summary)
        table(dest/"scores.tsv",outputs)
    write(dest/"verified.json",dict(dataset=name,job=os.environ["SLURM_JOB_ID"],clock=clock,
         code=digest(__file__),source=digest(source),files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
