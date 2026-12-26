"""R356. Single conditional R338 yeast transfer, evaluated by R158 group co-membership."""
import os
import sys

import numpy as np
import rival_stress as policy
from combined_yeast import groups
from common import ARCHIVE,REC,digest,read,timed,write
from fresh_verify import inputs
from panel import rows
from partial_review import source
from report import table
import ygob_confirmation as yc

PRIOR = REC/"results/R355-transfer"
ROOT = REC/"confirmation/R140-ygob-phy"


def eligible(results):
    return (len(results)==2 and {r["stage"] for r in results}=={"rival12","rival20"} and
            all(r["passed"]=="True" and int(r["attempted"])==20 and int(r["pairs"])>=4
                and int(r["extra_tp"])>0 for r in results))


def project(root,dest,lock):
    if lock!=policy.lock():
        raise ValueError("Changed policy")
    receipt = inputs(root)
    if receipt["dataset"]!="ygob" or receipt["mode"]!="phy":
        raise ValueError("Wrong dataset")
    # Present the already verified production input manifest using the replay schema.
    layout = dest/"replay_input"
    layout.mkdir()
    for key in ("input","out","metrics.json"):
        (layout/key).symlink_to(root/key)
    manifest = read(root/"manifest.json")["inputs"]
    write(layout/"command.json",dict(inputs={"input/"+k:v for k,v in manifest.items()},
          source=digest(root/"manifest.json"),receipt=receipt))
    ids,native,extra,meta = policy.predict(layout,dest/"overlay")
    with np.load(dest/"overlay/placements.npz") as data:
        candidates = {k:groups(list(ids),data[v]) for k,v in (("recovery","original"),("challenger","final"))}
    original = yc.groups(root,"phy")
    if ({frozenset(g) for g in original.values()}!=
        {frozenset(g) for g in candidates["recovery"].values()}):
        raise ValueError("Inconsistent root-group projection")
    return candidates,dict(**meta,old_native=len(native),extra_native=len(extra))


def score(candidates,dest):
    _,_,_,_,pillars,universe = yc.ygob.preflight(ARCHIVE)
    known = yc.membership(pillars)
    truth = yc.projected(pillars,universe)
    folder = REC/"results/R158-ygob"
    source(folder)
    records = read(folder/"phy_pillars.json")
    scores = {"control":records["control"]}
    kept = []
    old = yc.projected(candidates["recovery"],known)
    for name,called in candidates.items():
        result = yc.score_groups(called,pillars,universe)
        if (yc.ygob.assess(called,pillars,universe)!={k:v for k,v in result.items() if k!="records"}
            or name=="recovery" and records[name]!=result):
            raise ValueError("Independent scores differ")
        owners = yc.membership(called)
        after = yc.projected(called,known)
        gain = yc.change(truth,old,after)
        if (set(owners)!=universe or not old<=after or
                result["counts"]!=dict(tp=len(after&truth),fp=len(after-truth),fn=len(truth-after))):
            raise ValueError("Incorrect coverage or closure")
        stats = dict(groups=len(called),singletons=sum(len(g)==1 for g in called.values()),
                     exact=result["exact_reference_groups"],
                     fragmented=sum(len({owners[x] for x in p})>1 for p in pillars.values()),
                     merged=sum(len({known[x] for x in g if x in known})>1 for g in called.values()))
        scores[name] = result
        kept.append(dict(experiment=name,**result["metrics"],**result["counts"],**stats,**gain))
    table(dest/"scores.tsv",kept)
    write(dest/"pillars.json",scores)
    return scores


def contrast(scores):
    for base in ("control","recovery"):
        paired = yc.paired_bootstrap(scores,baseline=base,replicates=20000,seed=61125)
        for k,stats in paired["comparisons"]["challenger"].items():
            a,b = scores[base]["metrics"][k],scores["challenger"]["metrics"][k]
            if abs(stats["difference_percentage_points"]/100-(b-a))>1e-14:
                raise ValueError("Bootstrap mismatch")
            lo,hi = stats["paired_95_percent_ci"]
            yield dict(baseline=base,metric=k,control=a,candidate=b,delta=b-a,
                       low=lo/100,high=hi/100,preserved=b>=a)


def run(dest):
    source(PRIOR)
    if not eligible(list(rows(PRIOR/"gate.tsv"))):
        print("Not eligible. No yeast data accessed.")
        return
    binding = policy.lock()
    dest.mkdir()
    clock = {}
    with timed(clock,"policy"):
        candidates,account = project(ROOT,dest,binding)
        table(dest/"projection.tsv",[account])
    with timed(clock,"reference"):
        scores = score(candidates,dest)
    with timed(clock,"uncertainty"):
        table(dest/"contrast.tsv",list(contrast(scores)))
    if binding!=policy.lock():
        raise ValueError("Unmatched prediction method")
    write(dest/"verified.json",dict(dataset="ygob",job=os.environ["SLURM_JOB_ID"],clock=clock,
        code=digest(__file__),lock=binding,parent=digest(PRIOR/"verified.json"),
        files={p.name:digest(p) for p in dest.iterdir() if p.is_file()}))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1])
