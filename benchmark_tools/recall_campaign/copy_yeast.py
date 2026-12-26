"""R255. Fixed W/P transfer to yeast pillars; these are group co-membership scores."""
import os
import sys
import numpy as np
from copy_method import predict,ORDER
from copy_panel import W,P,lock
from combined_yeast import groups
from common import ARCHIVE,HERE,REC,digest,read,timed,write
from fresh_verify import inputs
from report import table
from stress_cli import validate
import ygob_confirmation as yc


def check_priority(control,w,p,wp):
    # P proposals sharing a W source lose the entire component.
    if control or not w<=wp or not wp<=w|p:
        raise ValueError("Unexpected conflict resolution")


def binding():
    validate()
    evidence = {}
    for tag in ("ob","three","qfo"):
        base = REC/f"results/R252-{tag}"
        check = read(base/"verified.json")
        if (digest(HERE/"copy_replay.py")!=check["code"] or digest(base/"wp.npz")!=check["files"]["wp.npz"]
                or digest(base/"counts.tsv")!=check["files"]["counts.tsv"]):
            raise ValueError("Reconstruction changed")
        evidence[tag] = digest(base/"verified.json")
    return dict(method=digest(HERE/"copy_method.py"),policy=lock(),W=W,P=P,order=ORDER,
                evidence=evidence,code=digest(__file__),audit=digest(HERE/"ygob_confirmation.py"))


def project(root,dest,clock):
    with timed(clock,"verify"):
        receipt = inputs(root)
        if receipt["dataset"]!="ygob" or receipt["mode"]!="phy":
            raise ValueError("Wrong control")
        for item in ("input","out","metrics.json"):
            (dest/item).symlink_to(root/item)
        write(dest/"inputs.json",dict(receipt=receipt,lock=binding()))
    with timed(clock,"project"):
        names,_,native,g,details,arms = predict(dest,16)
        candidates = {"recovery":groups(names,g)}
        projections = []
        for label in ORDER:
            new,extra,counts = arms[label]
            candidates[label] = groups(names,new)
            projections.append(dict(experiment=label,**details,**counts,native=len(native),
                                    proposed=len(native)+len(extra)))
        w,p,wp = [set(arms[label][1]) for label in ORDER]
        check_priority(set(),w,p,wp)
        if len(wp)+arms["WP"][2]["dropped"]!=len(w)+len(p):
            raise ValueError("Unexpected join overlap")
        table(dest/"projection.tsv",projections)
    return candidates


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
        check_priority(*changes)
        table(dest/"scores.tsv",rows)
        write(dest/"pillars.json",scores)
    with timed(clock,"bootstrap"):
        intervals=[]
        boot=yc.paired_bootstrap(scores,baseline="recovery",replicates=20000,seed=61125)
        for label in ORDER:
            for key,result in boot["comparisons"][label].items():
                a,b=baseline["metrics"][key],scores[label]["metrics"][key]
                if abs(result["difference_percentage_points"]/100-(b-a))>1e-14:
                    raise ValueError("Wrong bootstrap estimate")
                lo,hi=result["paired_95_percent_ci"]
                intervals.append(dict(experiment=label,metric=key,control=a,candidate=b,delta=b-a,
                                      low=lo/100,high=hi/100,nonnegative=b>=a))
        table(dest/"contrast.tsv",intervals)


def run(dest):
    first = binding()
    dest.mkdir()
    root = REC/"confirmation/R140-ygob-phy"
    clock = {}
    candidates = project(root,dest,clock)
    evaluate(root,dest,clock,candidates)
    if binding()!=first:
        raise ValueError("Changed methods")
    write(dest/"verified.json",dict(dataset="ygob",clock=clock,job=os.environ["SLURM_JOB_ID"],
          **first,files={p.name:digest(p) for p in dest.iterdir() if p.is_file() and not p.is_symlink()}))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1])
