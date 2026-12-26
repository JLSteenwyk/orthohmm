"""R217. Transfer the complete locked prediction to read-only R140, no tuning."""
from collections import defaultdict
import os
import sys
import numpy as np
from combined_challenge import predict,challenge,validate,CHOICE
from common import ARCHIVE,HERE,REC,digest,read,timed,write
from fresh_verify import inputs
from report import table
import ygob_confirmation as yc


def groups(names,assignment):
    if len(set(names))!=len(names):
        raise ValueError("Not a unique universe")
    by_id=defaultdict(list)
    for name,key in zip(names,assignment,strict=True):
        by_id[str(int(key))].append(name)
    return dict(by_id)


def locked(root,dest,clock,sha):
    validate()
    challenge(sha)
    with timed(clock,"verify"):
        receipt=inputs(root)
        if receipt["dataset"]!="ygob" or receipt["mode"]!="phy":
            raise ValueError("Wrong arm")
        for item in ("input","out","metrics.json"):
            (dest/item).symlink_to(root/item)
    with timed(clock,"projection"):
        names,ids,native,proposed,g,new,details=predict(dest)
        data=np.load(dest/"projection.npz")
        candidates={"recovery":groups(names,g),"M":groups(names,data["m"]),
                    "L":groups(names,data["l"]),CHOICE:groups(names,new)}
        if not np.array_equal(new,data["final"]):
            raise ValueError("Changed predictions")
        details.update(native=len(native),proposed=len(proposed))
        write(dest/"inputs.json",dict(sha=sha,receipt=receipt,details=details))
    return candidates,details


def evaluate(root,dest,clock,candidates):
    with timed(clock,"reference"):
        _,_,_,_,pillars,universe=yc.ygob.preflight(ARCHIVE)
        original=yc.groups(root,"phy")
        src=REC/"results/R158-ygob"
        scorefile=src/"phy_pillars.json"
        if digest(scorefile)!=read(src/"verified.json")["files"][scorefile.name]:
            raise ValueError("Prior results changed")
        baseline=read(scorefile)["recovery"]
        if (yc.score_groups(original,pillars,universe)!=baseline or
              {frozenset(t) for t in original.values()}!={frozenset(t) for t in candidates["recovery"].values()}):
            raise ValueError("Different control")
        known=yc.membership(pillars)
        truth=yc.projected(pillars,universe)
        before=yc.projected(original,known)
    scores={}
    rows=[]
    changes=[]
    with timed(clock,"score"):
        for name,calls in candidates.items():
            result=yc.score_groups(calls,pillars,universe)
            if yc.ygob.assess(calls,pillars,universe)!={k:v for k,v in result.items() if k!="records"}:
                raise ValueError("Changed scores")
            scores[name]=result
            after=yc.projected(calls,known)
            gain=yc.change(truth,before,after)
            if gain["lost_tp"] or gain["removed_fp"]:
                raise ValueError("Not additive on pillars")
            owners=yc.membership(calls)
            if set(owners)!=universe:
                raise ValueError("Missing genes")
            stats=dict(groups=len(calls),singletons=sum(len(v)==1 for v in calls.values()),
                       exact=result["exact_reference_groups"],
                       fragmented=sum(len({owners[g] for g in p})>1 for p in pillars.values()),
                       merged=sum(len({known[g] for g in part if g in known})>1 for part in calls.values()))
            rows.append(dict(experiment=name,**result["metrics"],**result["counts"],**stats,**gain))
            changes.append(after-before)
        if changes[1]&changes[2] or changes[1]|changes[2]!=changes[3]:
            raise ValueError("Non-disjoint changes")
        table(dest/"scores.tsv",rows)
        write(dest/"pillars.json",scores)
    with timed(clock,"bootstrap"):
        intervals=[]
        boot=yc.paired_bootstrap({"recovery":baseline,CHOICE:scores[CHOICE]},baseline="recovery",
                                 replicates=20000,seed=61125)
        for key,result in boot["comparisons"][CHOICE].items():
            a,b=baseline["metrics"][key],scores[CHOICE]["metrics"][key]
            if abs(result["difference_percentage_points"]/100-(b-a))>1e-14:
                raise ValueError("Wrong bootstrap estimate")
            lo,hi=result["paired_95_percent_ci"]
            intervals.append(dict(experiment=CHOICE,metric=key,control=a,candidate=b,delta=b-a,
                                  low=lo/100,high=hi/100,nonnegative=b>=a))
        table(dest/"contrast.tsv",intervals)


def run(dest,sha):
    dest.mkdir()
    root=REC/"confirmation/R140-ygob-phy"
    clock={}
    candidates,details=locked(root,dest,clock,sha)
    table(dest/"projection.tsv",[details])
    evaluate(root,dest,clock,candidates)
    validate()
    challenge(sha)
    write(dest/"verified.json",dict(dataset="ygob",clock=clock,job=os.environ["SLURM_JOB_ID"],
          code=digest(__file__),projection=digest(HERE/"combined_challenge.py"),
          files={p.name:digest(p) for p in dest.iterdir() if p.is_file() and not p.is_symlink()}))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1],sys.argv[2])
