"""R535. Compute the best-case bound for the two locked gap-supported components."""
from collections import defaultdict
import os
import sys

import numpy as np

import gap_character_score as trial
from common import REC,HERE,digest,write,timed,read
from panel import rows,ENDPOINTS
from report import table
from reference import Dataset
from screen_combine import cache
from scores import Outcome


def choose(screen,scores,expected):
    details=defaultdict(dict)
    for r in scores:
        arm=details[r["experiment"]]
        if r["endpoint"] in arm:
            raise ValueError("Repeated endpoint")
        arm[r["endpoint"]]=r
    choices=[]
    for row in screen:
        key=row["experiment"]
        if (row["point_gate"]!="True" or not float(row["d_mean"])>0 or
                key.split(":")[1] not in trial.SUPPORT):
            continue
        if set(details[key])!=set(expected):
            raise ValueError("Incomplete panel")
        per={}
        passed=True
        for r in details[key].values():
            n=int(r["extra_pairs"])
            if per.setdefault(r["dataset"],n)!=n:
                raise ValueError("Unequal pair counts")
            passed &= all(float(r["vs_selected_delta_"+k])>=0 for k in ("precision","recall","f1"))
        if passed:
            choices.append((-float(row["mean_F1"]),sum(per.values()),key))
    if not choices:
        raise ValueError("No jointly eligible arms")
    winner=min(choices)[-1]
    return winner,details[winner]


def identical_report(raw,combined):
    # The union-of-fields writer fills columns absent from a whole source.
    return len(raw)==len(combined) and all(
        left.keys()<=right.keys() and all(left.get(k,"NA")==v for k,v in right.items())
        for left,right in zip(raw,combined)
    )


def lock(tag):
    flat=list(rows(HERE/f"{tag}_scores.tsv"))
    for stamp in rows(HERE/f"{tag}_jobs.tsv"):
        ds=stamp["dataset"]
        folder=REC/f"results/{tag}-{ds}"
        inputs=folder/"verified.json"
        receipt=read(inputs)
        if (stamp["sha256"]!=digest(inputs) or receipt["code"]!=digest(trial.__file__)
                or receipt["files"]["scores.tsv"]!=digest(folder/"scores.tsv")
                or receipt["source"]!=digest(REC/f"results/R532-{ds}/verified.json")
                or not identical_report([dict(dataset=ds,**r) for r in rows(folder/"scores.tsv")],
                                        [r for r in flat if r["dataset"]==ds])):
            raise ValueError("Different trial")
    return choose(rows(HERE/f"{tag}_screen.tsv"),flat,
                  ENDPOINTS if tag=="R534" else ("VGNC","SwissTrees","TreeFam-A"))


def run(dest):
    trial.effect.gc.model.validate()
    dest.mkdir()
    clock={}
    with timed(clock,"input"):
        ext,group=lock("R534")
        inner,_=lock("R534i")
        d=Dataset("qfo")
        b=cache(d,"R135","phy")
        g,native=b["groups"],b["keys"]
        x=trial.effect.load(d,b,"external")
        y=trial.effect.load(d,b,"internal")
    with timed(clock,"eligibility"):
        use,=(v for k,v in trial.rules(x,False) if k==ext)
        merge=trial.earlier.policy.merge
        order=trial.earlier.policy.rank(x)
        proposed,a,_=merge.selected(g,x["keys"],merge.inventory(g,d.sp,x["keys"]),order[use[order]],4)
        keep,=(v for k,v in trial.rules(y,True) if k==inner)
        b=y["keys"][keep]
        guard=trial.earlier.fixed
        extra=guard.check(g,proposed,d.sp,native,a,b)
    with timed(clock,"bound"):
        results=[]
        for r in d.refs:
            old=Outcome(r,pairs=native)
            for leg,calls in ((("R534",ext),a),(("R534i",inner),b)):
                guard.reproduce(leg,r,trial.effect.addition(r,old,calls),len(calls))
            # Remove all errors in additions only. This is intentionally
            # impossible in an application and is not a prediction.
            best=trial.effect.ceiling(r,old,trial.effect.contains(extra,r.keys))
            results.append(dict(endpoint=r.name,original=old.score[2],**best))
        for ep in ("OrthoBench","Three Kingdoms"):
            entry=group[ep]
            gain=float(entry["vs_selected_delta_f1"])
            results.append(dict(endpoint=ep,original=float(entry["f1"])-gain,max_f1=entry["f1"],
                                max_gain=gain))
        ceiling=sum(r["max_gain"] for r in results)/5
        table(dest/"bounds.tsv",[dict(external=ext,internal=inner,**r,mean_bound=ceiling,
                                     worth_combining=ceiling>=.002) for r in results])
    write(dest/"verified.json",dict(dataset="qfo",job=os.environ["SLURM_JOB_ID"],clock=clock,
          code=digest(__file__),prior=digest(trial.__file__),files={"bounds.tsv":digest(dest/"bounds.tsv")}))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1])
