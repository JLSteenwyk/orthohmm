"""R490: internally paired comparison with and without species quartet evidence."""
import os
import sys
from types import SimpleNamespace
import numpy as np

import simulate_joins as sim
import guide_screen as screen
from common import REC,digest,read,task_cpus,timed,write
from panel import rows
from reference import contains
from report import table

design,trial=screen.design,sim.trial


def cross(keys,g):
    return keys[g[keys//len(g)]!=g[keys%len(g)]]


def effect(calls,truth,lost,extra,out,before=None):
    result=np.sort(np.r_[calls[~contains(lost,calls)],extra])
    if len(result)!=len(calls)+len(extra)-len(lost) or np.any(np.diff(result)<=0):
        raise ValueError("Inconsistent edits")
    # Native R176 relationships may span root groups. Do not silently
    # filter them, but prohibit creating, losing or reclassifying any.
    existing=np.empty(0,np.int64) if before is None else cross(calls,before)
    if not np.array_equal(existing,cross(result,out)) or not contains(result,existing).all():
        raise ValueError("Inconsistent families")
    score=trial.summary(result,truth)
    gross=dict(additions=len(extra),withdrawals=len(lost),
               added_tp=int(contains(truth,extra).sum()),lost_tp=int(contains(truth,lost).sum()))
    if (score["tp"]-int(contains(truth,calls).sum())!=gross["added_tp"]-gross["lost_tp"]
            or score["tp"]+score["fp"]!=len(result)):
        raise ValueError("Invalid contingency")
    return score,gross,result


def case(stage,folder,row,expected):
    pre,arms,sp,lengths,h,truth=trial.simulated(row,stage,folder)
    key=dict(stage=stage,condition=row["condition"],seed=int(row["seed"]))
    if "phy" not in arms:
        return dict(**key,status="unavailable"),[],[]
    name=folder/f"{row['condition']}_{row['seed']}"
    seq,phy=name/"seq",name/"phy"
    db=sim.sequences(seq,lengths)
    prior,can,_,_=arms["phy"]
    _,g,calls,items,hit=next(item for item in sim.proposals(pre,arms,sp,lengths,h,seq)
                             if item[0]=="phy")
    _,islands=trial.rec.RecoveryPlan.prepare(sp,pre,can,lengths,h,phylogenetic=True).recover(prior)
    guide=design.mapping(SimpleNamespace(sp=sp,ids={v:i for i,v in enumerate(db.ids)},
                                         out=phy/"out",root=phy))
    data,jobs,wanted=design.panels(prior,g,sp,lengths,calls,islands,items)
    evidence=design.probe.rescore(db,sp,wanted,task_cpus()) if len(wanted) else {}
    if evidence:
        design.probe.verify_overlap(len(sp),evidence,hit)
    design.apply(data,jobs,wanted,sp,guide,evidence)
    support=[dict(**key,**v) for v in design.describe(data)]
    baseline=trial.summary(calls,truth)
    output,parents=[],{}
    for label,z,take,revert in screen.variants(data):
        base,policy=label.split(":")
        out,lost,new,joins=screen.apply(prior,g,sp,calls,z,take,revert)
        score,gross,result=effect(calls,truth,lost,new,out,g)
        if policy=="original":
            parents[base]=result
            if base=="retained":
                if not np.array_equal(result,calls):
                    raise ValueError("Different native control")
            else:
                ref=expected.pop((stage,key["condition"],key["seed"],base))
                if any(score[k]!=int(ref[k]) or baseline[k]!=int(ref[k])-int(ref["d_"+k])
                       for k in ("tp","fp","fn")):
                    raise ValueError("R187c mismatch")
        delta={"d_"+k:v-baseline[k] for k,v in score.items()}
        edited=len(np.setxor1d(result,parents[base],assume_unique=True))
        output.append(dict(**key,experiment=label,joins=joins,parents_reverted=len(revert),
                           parent_edits=edited,cross_roots=len(cross(calls,g)),**gross,**score,**delta))
    return dict(**key,status="complete"),support,output


def run(dest):
    design.probe.validate()
    src=REC/"results/R187c-dev"
    if digest(src/"cases.tsv")!=read(src/"verified.json")["files"]["cases.tsv"]:
        raise ValueError("R187c changed")
    expected={(r["stage"],r["condition"],int(r["seed"]),r["experiment"]):r
              for r in rows(src/"cases.tsv") if r["mode"]=="phy" and r["experiment"] in screen.BASES}
    if len(expected)!=98*len(screen.BASES):
        raise ValueError("Missing controls")
    dest.mkdir()
    clock,attempts,signals,cases={},[],[],[]
    for stage,folder,row in trial.sim_cases():
        if stage not in ("dev","validation"):
            raise ValueError("Exposed cases only")
        with timed(clock,f"{stage}_{row['condition']}_{row['seed']}"):
            a,b,c=case(stage,folder,row,expected)
            attempts.append(a)
            signals.extend(b)
            cases.extend(c)
    if expected or len(attempts)!=105 or len(cases)!=98*58 or len(signals)!=98*4:
        raise ValueError("Incomplete panel")
    table(dest/"attempts.tsv",attempts)
    table(dest/"support.tsv",signals)
    table(dest/"cases.tsv",cases)
    write(dest/"verified.json",dict(dataset="dev",job=os.environ["SLURM_JOB_ID"],clock=clock,
          source=digest(__file__),method=digest(design.__file__),screen=digest(screen.__file__),
          kernel=digest(design.probe.__file__),files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1])
