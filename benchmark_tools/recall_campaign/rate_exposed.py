"""R496. Relative HMM evidence on the exposed cases only, using R490b native sets."""
from collections import defaultdict
import os
import sys
import numpy as np

import guide_standard as standard
import rate_screen as design
from common import HERE,REC,digest,task_cpus,timed,write
from other_reports import collect
from panel import rows
from partial_review import source
from quartet_review import decision,summary
from report import table

trial,sim,method=standard.trial,standard.sim,design.method


def case(stage,folder,row,expected):
    pre,arms,sp,lengths,h,truth=trial.simulated(row,stage,folder)
    key=dict(stage=stage,condition=row["condition"],seed=int(row["seed"]))
    if "phy" not in arms:
        return dict(**key,status="unavailable"),[],[]
    seq=folder/f"{row['condition']}_{row['seed']}"/"seq"
    prior,can,_,_=arms["phy"]
    _,g,calls,items,hit=next(q for q in sim.proposals(pre,arms,sp,lengths,h,seq) if q[0]=="phy")
    _,islands=trial.rec.RecoveryPlan.prepare(sp,pre,can,lengths,h,phylogenetic=True).recover(prior)
    data,jobs,wanted,background=method.layout(prior,g,sp,lengths,calls,islands,items)
    rates,n,both=method.normalized(sim.sequences(seq,lengths),sp,wanted,background,task_cpus())
    if len(wanted):
        method.probe.verify_overlap(len(sp),both,hit)
    method.populate(data,jobs,wanted,rates)
    coverage=[dict(**key,usable_species_pairs=n,anchors=len(background),**z) for z in method.totals(data)]
    initial=trial.summary(calls,truth)
    results,parents=[],{}
    for code,z,mask,revert in design.variants(data):
        base,policy=code.split(":")
        out,lost,new,joins=design.reference.apply(prior,g,sp,calls,z,mask,revert)
        score,gross,result=standard.effect(calls,truth,lost,new,out,g)
        if policy=="original":
            previous=expected.pop((stage,key["condition"],key["seed"],code))
            if any(score[k]!=int(previous[k]) for k in ("tp","fp","fn")):
                raise ValueError("R490b original differs")
            parents[base]=result
        edits=np.setxor1d(result,parents[base],assume_unique=True)
        results.append(dict(**key,experiment=code,joins=joins,parent_edits=len(edits),
                cross_roots=len(standard.cross(calls,g)),**gross,**score,
                **{"d_"+k:v-initial[k] for k,v in score.items()}))
    return dict(**key,status="complete"),coverage,results


def run(dest):
    method.probe.validate()
    job,=rows(HERE/"R490b_jobs.tsv")
    previous=REC/"results/R490b-dev"
    source(previous,job["sha256"])
    choices={(v["stage"],v["condition"],int(v["seed"]),v["experiment"]):v for v in rows(previous/"cases.tsv")
             if v["experiment"].endswith(":original")}
    if len(choices)!=98*4:
        raise ValueError("Incomplete references")
    dest.mkdir()
    clock,attempts,support,cases={},[],[],[]
    for stage,folder,row in trial.sim_cases():
        if stage not in ("dev","validation"):
            raise ValueError("Not exposed")
        with timed(clock,f"{stage}_{row['condition']}_{row['seed']}"):
            a,b,c=case(stage,folder,row,choices)
            attempts.append(a)
            support.extend(b)
            cases.extend(c)
    if choices or len(attempts)!=105 or len(cases)!=98*design.COUNT or len(support)!=98*4:
        raise ValueError("Different panel")
    for name,data in (("attempts",attempts),("support",support),("cases",cases)):
        table(dest/(name+".tsv"),data)
    write(dest/"verified.json",dict(dataset="dev",job=os.environ["SLURM_JOB_ID"],clock=clock,
          source=digest(__file__),method=digest(method.__file__),screen=digest(design.__file__),
          kernel=digest(method.probe.__file__),projection=digest(design.reference.__file__),
          parent=job["sha256"],files={p.name:digest(p) for p in dest.iterdir()}))


def resolve(decisions):
    lookup={v["experiment"]:v for v in decisions}
    winners=[]
    for name,r in lookup.items():
        ablate=[lookup[k] for k in design.components(name)]
        if any(v["point"] not in ("True","False") for v in ablate):
            raise ValueError("Bad point indicator")
        safe=all(z["point"]=="True" and min(z["min_P"],z["min_R"],z["min_F"])>=0 for z in ablate)
        r.update(safe_components=safe,advance=safe and r["advance"])
        if r["advance"]:
            winners.append(r)
    if winners:
        choice=min(winners,key=lambda r:(-float(r["d_mean"]),-r["min_P"],r["experiment"]))
        choice["selected"]=True
    return winners


def review():
    collect("R496",["dev"],["attempts","support"])
    job,=rows(HERE/"R496_jobs.tsv")
    base=REC/"results/R496-dev"
    outcome=source(base,job["sha256"])
    for k in ("R494","R495"):
        for info in rows(HERE/(k+"_jobs.tsv")):
            proof=source(REC/("results/"+k+"-"+info["dataset"]),info["sha256"])
            if k=="R494":
                if proof["code"]!=outcome["method"] or proof["kernel"]!=outcome["kernel"]:
                    raise ValueError("Different pair procedure")
            elif proof["code"]!=outcome["screen"] or proof["projection"]!=outcome["projection"]:
                raise ValueError("Different policy")
    uid=lambda r:(r["stage"],r["condition"],r["seed"])
    attempts=list(rows(base/"attempts.tsv"))
    ready={uid(r) for r in attempts if r["status"]=="complete"}
    if len(attempts)!=105 or len(ready)!=98 or attempts!=list(rows(REC/"results/R490b-dev/attempts.tsv")):
        raise ValueError("Inconsistent panel")
    groups=defaultdict(list)
    for r in rows(base/"cases.tsv"):
        groups[r["experiment"]].append(r)
    decisions,details=[],[]
    for real in rows(HERE/"R495_screen.tsv"):
        name=real["experiment"]
        part=groups.pop(name)
        if len(part)!=98 or set(map(uid,part))!=ready:
            raise ValueError("Incomplete histories")
        by=defaultdict(list)
        for v in part:
            by[v["stage"],v["condition"]].append(v)
        for (stage,setting),block in sorted(by.items()):
            details.append(dict(experiment=name,stage=stage,condition=setting,**summary(block),
                                parent_edits=sum(int(r["parent_edits"]) for r in block)))
        decisions.append(decision(real,part))
    if groups or len(decisions)!=design.COUNT:
        raise ValueError("Number of trials")
    print(len(resolve(decisions)),"eligible")
    table(HERE/"R496_decisions.tsv",decisions)
    table(HERE/"R496_conditions.tsv",details)


if __name__=="__main__":
    if sys.argv[1]=="review":
        review()
    else:
        run(REC/"results"/sys.argv[1])
