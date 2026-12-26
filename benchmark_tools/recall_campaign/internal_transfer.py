"""R325. Distinguish gains shared by native paths, assignments and revised speciation."""
from itertools import product
import sys
import os

import numpy as np
import slot_screen as allocation
import combined_corners as corners
from common import REC,HERE,write,timed,digest
from panel import rows
from reference import Dataset,contains
from report import table
from scores import Outcome
from screen_combine import cache
from screen_inparalogs import addition
from screen_islands import controls

PROPOSAL = "relative_0.05_reciprocal_outgroup_inside"
CANDIDATE = "ANH"
FIXED = {"A":("R324",PROPOSAL),"N":("R270",corners.NATIVE),"T":("R211","M0L0T1")}


def inputs(d,arm):
    records = [r for r in rows(HERE/"R324_summary.tsv") if r["protected"]=="True"]
    best = min(records,key=lambda r:(-float(r["contribution"]),r["experiment"]))
    if best["experiment"]!=PROPOSAL:
        raise ValueError("Unexpected selection")
    z = cache(d,"R321","selection")
    chosen, = [add for name,add,other in allocation.rules(arm["groups"],z) if name==PROPOSAL and not other]
    f = cache(d,"R269","native")["events"]
    independent = f["key"][f["separate"]]
    prior = cache(d,"R201","prior")
    h = corners.rec.Leaders(*(prior[k] for k in ("offset","target","score","runner")))
    events = cache(d,"R210","proposal")["keys"]
    model = allocation.proposal.evidence
    counts = model.observed(events,d.sp,corners.mapping(d),h,model.tracks(d.sp,h))
    return dict(A=chosen,N=independent,T=events,H=guard(events,counts))


def guard(keys,counts):
    positive,negative,_ = counts[:,0,:].T
    return keys[(positive>0)&(negative==0)]


def combine(options):
    for a,b,c in product(("","A"),("","N"),("","T","H")):
        tag = a+b+c
        calls = np.empty(0,np.int64)
        total = 0
        for label in tag:
            values = options[label]
            calls = np.union1d(calls,values)
            total+=len(values)
        yield tag or "base",calls,total-len(calls)


def verified(tag,ref,prediction):
    name,label = FIXED[tag]
    before, = [r for r in rows(HERE/f"{name}_scores.tsv") if r["experiment"]==label
                  and r["endpoint"]==ref.name]
    for k in ("tp","fp","fn","precision","recall","f1"):
        if prediction.summary[k]!=float(before[k]):
            raise ValueError("Failed control: "+tag+" "+k)


def contrast(d,arm,options):
    g,prior = arm["groups"],arm["keys"]
    original = controls(d)[-1]["phy"]
    active = [Outcome(r,pairs=prior) for r in d.refs]
    output,results = [],[]
    for label,extra,overlap in combine(options):
        x,y = np.divmod(extra,len(g))
        if np.any(g[x]!=g[y]) or np.any(d.sp[x]==d.sp[y]) or np.any(contains(prior,extra)):
            raise ValueError("Not an internal orthology rescue")
        shifts = []
        for r,base,start in zip(d.refs,active,original,strict=True):
            trial = addition(r,base,extra)
            if label in FIXED:
                verified(label,r,trial)
            if label==CANDIDATE:
                direct = Outcome(r,pairs=np.union1d(prior,extra))
                if trial.fp!=direct.fp or not np.array_equal(trial.pred,direct.pred):
                    raise ValueError("Set readback failed")
            change = trial.change(base)
            shifts.append([change["delta_"+k] for k in ("precision","recall","f1")])
            output.append(dict(experiment=label,mode="phy",endpoint=r.name,**trial.summary,
                     **trial.change(start),**{"vs_selected_"+k:v for k,v in change.items()},
                     native=len(prior)+len(extra),extra_pairs=len(extra),overlap=overlap))
        x = np.array(shifts)
        delta = x[:,2].sum()/5
        results.append(dict(experiment=label,d_mean=delta,min_dp=x[:,0].min(),min_dr=x[:,1].min(),
                    min_df=x[:,2].min(),extra_pairs=len(extra),overlap=overlap,
                    advance=label==CANDIDATE and delta>=.002 and x.min()>=0))
    return output,results


def run(dataset,dest):
    corners.validate()
    dest.mkdir()
    clock = {}
    with timed(clock,"input"):
        d = Dataset(dataset)
        prior = cache(d,"R135","phy")
        choices = inputs(d,prior)
        np.savez_compressed(dest/"rules.npz",**choices)
    with timed(clock,"score"):
        output,stats = contrast(d,prior,choices)
        table(dest/"scores.tsv",output)
        table(dest/"summary.tsv",stats)
    write(dest/"verified.json",dict(job=os.environ["SLURM_JOB_ID"],dataset=dataset,clock=clock,
               code=digest(__file__),files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
