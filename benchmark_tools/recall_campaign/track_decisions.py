"""R319. Attribute both losses and gains, with no edits to existing memberships."""
import os
import sys
import time

import numpy as np
import track_evidence as source
from common import REC,digest,read,timed,write
from report import table
from reference import Dataset,contains
from scores import Outcome
from screen_islands import controls


def rules(z):
    (_,native,root),(_,left,a),(_,right,b) = source.chunks(z)
    empty = native[:0]
    for level,index in (("unique",0),("strong",1)):
        for nodes in (1,2):
            def additions(keys,count):
                same,veto,_ = count[:,index,:].T
                return keys[(same>=nodes)&(veto==0)]
            inner,free = additions(left,a),additions(right,b)
            all_keys = np.union1d(inner,free)
            if len(all_keys)!=len(inner)+len(free):
                raise ValueError("Non-disjoint proposals")
            same,opp,both = root[:,index,:].T
            veto = native[(opp>=nodes)&(same==0)]
            double = native[(both>=nodes)&(same==0)]
            prefix = f"{level}_{nodes}_"
            for where,add in (("inside",inner),("free",free),("both",all_keys),("none",empty)):
                for what,remove in (("retain",empty),("partial",veto),("full",double)):
                    if where!="none" or what!="retain":
                        yield prefix+where+"_"+what,add,remove


def score(r,before,extra,removed):
    a = Outcome(r,pairs=extra)
    d = Outcome(r,pairs=removed)
    if np.any(a.tp&before.tp) or np.any(d.tp&~before.tp) or a.fp&before.fp or not d.fp<=before.fp:
        raise ValueError("Misassigned contribution")
    result = Outcome(r,pred=(before.pred|a.pred)&~d.pred,fp=(before.fp-d.fp)|a.fp)
    # Diagnostic bound only, never a policy: apply additions only to true
    # positives and subtract only false positives. Oracle uses no simultaneous
    # membership constraints and is unattainable as a prediction method.
    bound = Outcome(r,pred=(before.pred|a.tp)&~(d.pred&~d.tp),fp=before.fp-d.fp)
    return result,bound


def compare(d,z,control,old):
    results,tally = [],[]
    base = [Outcome(r,pairs=control) for r in d.refs]
    if not np.array_equal(control,next(source.chunks(z))[1]):
        raise ValueError("Changed native predictions")
    for name,add,drop in rules(z):
        start = time.monotonic(),time.process_time()
        if np.any(np.diff(add)<=0) or np.any(np.diff(drop)<=0):
            raise ValueError("Invalid sort or repeated keys")
        actual,best = [],[]
        for ref,before,default in zip(d.refs,base,old,strict=True):
            result,ceiling = score(ref,before,add,drop)
            if name in ("unique_1_both_partial","strong_2_both_full"):
                check = Outcome(ref,pairs=np.union1d(control[~contains(drop,control)],add))
                if check.fp!=result.fp or not np.array_equal(check.pred,result.pred):
                    raise ValueError("Reconstruction failed")
            delta = result.change(before)
            actual.append([delta["delta_"+k] for k in ("precision","recall","f1")])
            best.append(ceiling.score[2]-before.score[2])
            results.append(dict(experiment=name,mode="phy",endpoint=ref.name,**result.summary,
                 **result.change(default),**{"vs_selected_"+k:v for k,v in delta.items()},
                 added=len(add),dropped=len(drop),native=len(control)+len(add)-len(drop),
                 oracle_d_f1=best[-1]))
        changes = np.array(actual)
        tally.append(dict(experiment=name,actual_contribution=changes[:,2].sum()/5,
                oracle_limit=sum(best)/5,min_dp=changes[:,0].min(),min_dr=changes[:,1].min(),
                min_df=changes[:,2].min(),protected=changes.min()>=0,
                score_wall_s=time.monotonic()-start[0],score_cpu_s=time.process_time()-start[1]))
    return results,tally


def run(dataset,dest):
    source.validate()
    dest.mkdir()
    clock = {}
    with timed(clock,"load"):
        d = Dataset(dataset)
        src = REC/f"results/R318-{dataset}/verified.json"
        if read(src)["code"]!=digest(source.__file__):
            raise ValueError("Changed proposal method")
        z = source.cache(d,"R318","tracks")
        pairs = source.cache(d,"R135","phy")["keys"]
        control = controls(d)[-1]["phy"]
    with timed(clock,"score"):
        output,summary = compare(d,z,pairs,control)
        table(dest/"scores.tsv",output)
        table(dest/"summary.tsv",summary)
    write(dest/"verified.json",dict(job=os.environ["SLURM_JOB_ID"],dataset=dataset,clock=clock,
        driver=digest(__file__),source=digest(src),files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
