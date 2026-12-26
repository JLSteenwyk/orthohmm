"""R380. Replicate R338 decisions and test the locked quartet veto on earlier exposures."""
from collections import defaultdict
import os
import sys

import numpy as np
import track_panel as panel
from common import REC,digest,task_cpus,timed,write
from family_space import edge_keys
from panel import rows
from partial_review import source
from report import table
from sim_replay import summary

prior = panel.verify
veto = prior.veto
method = prior.method
METRICS = ("precision","recall","f1")


def matched(g,sp,raw,db,cpu):
    items = []
    for base in panel.real.BASES:
        pairs = raw[base]
        code,count = np.unique(edge_keys(g,*np.divmod(pairs,len(g))),return_counts=True)
        a,b = np.divmod(code,len(g))
        items.append((base,dict(a=a,b=b,n=count),pairs))
    pool,_,more,_ = method.nominees(db,sp,items,cpu,widths=(5,))
    z = method.subset(raw,np.union1d(pool,more[5]),len(g))
    _,extra,account = prior.compare(g,sp,items,z,raw["native"])
    return extra,account


def cohort(control):
    original = REC/"results/R337-exposed"
    source(original)
    source(veto.rivals.SOURCE)
    expected = {f"{r['stage']}_{r['condition']}_{r['seed']}":r for r in rows(original/"cases.tsv")
                if r["experiment"]==prior.decision.RULE}
    inventory = {(r["stage"],r["condition"],int(r["seed"])):r["status"]
                 for r in rows(veto.rivals.SOURCE/"inventory.tsv")}
    if len(expected)!=98 or len(inventory)!=105:
        raise ValueError("Missing trials")
    for stage,folder,row in veto.study.trial.sim_cases():
        condition,seed = row["condition"],int(row["seed"])
        case = f"{condition}_{seed}"
        tag = f"{stage}_{case}"
        status = inventory.pop((stage,condition,seed))
        if (status=="ok")!=(tag in expected):
            raise ValueError("Unexpected availability")
        meta = dict(stage=stage,condition=condition,seed=seed)
        control.append(dict(**meta,status=status))
        if status!="ok":
            continue
        _,arms,sp,length,_,truth = veto.study.trial.simulated(row,stage,folder)
        raw = dict(np.load(veto.rivals.SOURCE/(tag+".npz")))
        if not np.array_equal(sp,raw["sp"]) or not np.array_equal(arms["phy"][0],raw["primary"]):
            raise ValueError("Wrong indexing")
        db = veto.study.original.sequences(folder/case/"seq",length)
        yield tag,meta,raw,db,truth,expected.pop(tag)
    if expected or inventory:
        raise ValueError("Incomplete earlier cohort")


def contrasts(values):
    groups = defaultdict(list)
    for v in values:
        groups[v["experiment"],v["stage"],v["condition"]].append(v)
    for (exp,stage,condition),data in sorted(groups.items()):
        if len({v["seed"] for v in data})!=len(data):
            raise ValueError("Duplicated trial")
        d = {k:np.mean([v[k] for v in data]) for m in METRICS for k in (m,"d_"+m)}
        yield dict(experiment=exp,stage=stage,condition=condition,n=len(data),**d,
             adheres=all(d["d_"+k]>=0 for k in METRICS),declines=sum(r["d_precision"]<0 for r in data),
             added_tp=sum(v["added_tp"] for v in data),added_fp=sum(v["added_fp"] for v in data))


def run(dest):
    build = panel.job.census.validate()
    passed,lock = panel.lock()
    cpu = task_cpus()
    dest.mkdir()
    clock,attempts,records,stats = {},[],[],[]
    for key,meta,raw,db,truth,expected in cohort(attempts):
        g,sp,native = (raw[k] for k in ("g","sp","native"))
        with timed(clock,key+"_verify"):
            extra,acct = matched(g,sp,raw,db,cpu)
            prior.check(expected,dict(**summary(np.sort(np.r_[native,extra]),truth),
                                      joins=acct["joins"],additions=len(extra)))
        choices,measured = panel.evidence(db,g,sp,extra,native,raw,cpu,clock,key+"_")
        stats.append(dict(**meta,**measured))
        with timed(clock,key+"_evaluate"):
            records.extend(dict(**meta,**r) for r in panel.study.evaluate(g,extra,native,truth,choices)
                      if r["experiment"] in passed)
    scores = list(contrasts(records))
    winner = [v for v in records if v["experiment"]==panel.CHOICE]
    if (len(records)!=98*31 or len(winner)!=98 or len(scores)!=14*31 or len(attempts)!=105
            or build!=panel.job.census.validate() or (passed,lock)!=panel.lock()):
        raise ValueError("Incomplete panel")
    for name,data in (("scores",scores),("winner",winner),("attempts",attempts),("work",stats),("cases",records)):
        table(dest/(name+".tsv"),data)
    write(dest/"verified.json",dict(dataset="exposed",lock=lock,clock=clock,source=digest(__file__),
           job=os.environ["SLURM_JOB_ID"],files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1])
