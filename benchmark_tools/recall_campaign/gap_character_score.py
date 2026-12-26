"""R534/534i. Frozen HMM and event rules with or without gap tract evidence."""
import os
import sys
import time

import gap_character_effect as effect
import contrast_score as earlier
from common import HERE, REC, digest, timed, write
from panel import rows
from reference import Dataset
from report import table
from scores import Outcome
from screen_combine import cache
from screen_divergence import assess

SUPPORT=("shared","distinguishes","bilateral","repeated","supported","exclusive","consensus")


def rules(z,inside):
    fn=earlier.internal_rules if inside else earlier.external_rules
    eligibility=[]
    for name,keep in fn(z):
        arm,kind=name.split(":")
        if kind!="none":
            break
        if not arm.endswith("_tree"):
            eligibility.append((arm,keep))
    if len(eligibility)!=(8 if inside else 6):
        raise ValueError("Unexpected arm collection")
    tests=effect.masks(z["gap"])
    for arm,ok in eligibility:
        yield arm+":none",ok
        for tag in (*SUPPORT,"veto","majority"):
            yield arm+":"+tag,ok&tests[tag]


def variants(g,sp,z):
    state=earlier.policy.merge.inventory(g,sp,z["keys"])
    order=earlier.policy.rank(z)
    for label,valid in rules(z,False):
        t,c=time.monotonic(),time.process_time()
        idx=order[valid[order]]
        new,keys,joins=earlier.policy.merge.selected(g,z["keys"],state,idx,4)
        yield label,new,keys,joins,dict(proposed=len(idx),wall_s=time.monotonic()-t,cpu_s=time.process_time()-c)


def check(ds,dest,inside,refs):
    source="R441i" if inside else "R441"
    prior={(r["endpoint"],r["experiment"]):r for r in rows(HERE/(source+"_scores.tsv")) if r["dataset"]==ds}
    controls=set()
    observed=set()
    for r in rows(dest/"scores.tsv"):
        key=r["endpoint"],r["experiment"]
        if key in observed:
            raise ValueError("Repeated criterion")
        observed.add(key)
        if key[1].endswith(":none"):
            controls.add(key)
            for field in ("tp","fp","fn","precision","recall","f1","groups","extra_pairs","native"):
                if float(prior[key][field])!=float(r[field]):
                    raise ValueError(("Failed control",key,field))
    wanted=len(refs)*(8 if inside else 6)
    if len(controls)!=wanted or len(observed)!=10*wanted:
        raise ValueError("Missing comparisons")


def run(ds,dest,internal):
    effect.gc.model.validate()
    clock={}
    dest.mkdir()
    with timed(clock,"input"):
        d=Dataset(ds)
        base=cache(d,"R135","phy")
        control=earlier.policy.controls(d)[-1]["phy"]
        z=effect.load(d,base,"internal" if internal else "external")
    with timed(clock,"assess"):
        if internal:
            current=[Outcome(r,pairs=base["keys"]) for r in d.refs]
            proposals=((name,z["keys"][keep]) for name,keep in rules(z,True))
            table(dest/"scores.tsv",assess(d,base,current,control,proposals))
        else:
            earlier.policy.score(d,dest,base,control,variants(base["groups"],d.sp,z))
        check(ds,dest,internal,d.refs)
    write(dest/"verified.json",dict(dataset=ds,job=os.environ["SLURM_JOB_ID"],clock=clock,
          code=digest(__file__),source=digest(REC/f"results/R532-{ds}/verified.json"),
          masks=digest(effect.__file__),controls=digest(earlier.__file__),internal=internal,
          files={"scores.tsv":digest(dest/"scores.tsv")}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2],len(sys.argv)>3 and sys.argv[3]=="internal")
