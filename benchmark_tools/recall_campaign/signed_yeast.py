"""R275. Fixed signed sequence rule; YGOB exposed transfer, never selection."""
from collections import defaultdict
import os
import sys

import numpy as np
import signed_transfer as method
from signed_panel import CHOICE,sealed
from common import ARCHIVE,REC,WORKING,digest,equivalent,read,task_cpus,timed,write
from fresh_verify import inputs
from panel import rows
from report import table
import ygob_confirmation as pillars


def calls(names,labels):
    grouped = defaultdict(list)
    for name,label in zip(names,labels,strict=True):
        grouped[str(int(label))].append(name)
    return dict(grouped)


def checked(root,key):
    path = root/key
    if digest(path)!=read(root/"verified.json")["files"][key]:
        raise ValueError("Changed prior outcome")
    return path


def run(dest):
    method.validate()
    code = sealed()
    root = REC/"confirmation/R141-ygob-seq"
    prior = REC/"results/R199b-ygob"
    field = REC/"results/R158-ygob"
    if inputs(root)["dataset"]!="ygob":
        raise ValueError("Wrong study")
    dest.mkdir()
    clock = {}
    with timed(clock,"prediction"):
        names,sp,(g,bridge,signed),record = method.predict(root,dest/"overlay",16)
        with np.load(checked(prior,"projection.npz")) as old:
            if not equivalent(g,old["groups"]) or not equivalent(bridge,old["proposed"]):
                raise ValueError("Unreproduced yeast partitions")
    with timed(clock,"reference"):
        _,_,_,_,truth,universe = pillars.ygob.preflight(ARCHIVE)
        roots = pillars.membership(truth)
        known = set(roots)
        original = pillars.groups(root,"seq")
        bench = pillars.projected(truth,universe)
        before = pillars.projected(original,known)
        scores = {"recovery":pillars.score_groups(original,truth,universe)}
        if (scores["recovery"]!=read(checked(field,"seq_pillars.json"))["recovery"]
                or pillars.projected(calls(names,g),known)!=before):
            raise ValueError("R138 mismatch")
        ref, = rows(checked(prior,"scores.tsv"))
        outcomes = []
        for tag,pred in (("bridge",bridge),(CHOICE,signed)):
            groups = calls(names,pred)
            value = pillars.score_groups(groups,truth,universe)
            if pillars.ygob.assess(groups,truth,universe)!={k:v for k,v in value.items() if k!="records"}:
                raise ValueError("Different scorer")
            scores[tag] = value
            after = pillars.projected(groups,known)
            assignment = pillars.membership(groups)
            events = pillars.change(bench,before,after)
            data = dict(experiment=tag,**value["metrics"],**value["counts"],**events,groups=len(groups),
                  singletons=sum(len(v)==1 for v in groups.values()),exact=value["exact_reference_groups"],
                  fragmented=sum(len({assignment[g] for g in p})>1 for p in truth.values()),
                  merged=sum(len({roots[g] for g in part if g in roots})>1 for part in groups.values()),
                  joins=record["joins"],splits=record["splits"] if tag!= "bridge" else 0)
            if tag=="bridge":
                if any(float(ref[k])!=data[k] for k in set(data)&set(ref) if k!="experiment"):
                    raise ValueError("Unreproduced R199b")
                projected = after
            elif (not after<=projected or not (projected-before)<=after):
                raise ValueError("Incompatible split")
            outcomes.append(data)
        table(dest/"scores.tsv",outcomes)
    with timed(clock,"resampling"):
        intervals = pillars.paired_bootstrap(scores,baseline="recovery",replicates=20000,seed=61125)
        contrast = []
        for tag,out in intervals["comparisons"].items():
            for metric,info in out.items():
                a = scores["recovery"]["metrics"][metric]
                b = scores[tag]["metrics"][metric]
                if abs(b-a-info["difference_percentage_points"]/100)>1e-14:
                    raise ValueError("Different bootstrap point")
                lo,hi = info["paired_95_percent_ci"]
                contrast.append(dict(experiment=tag,metric=metric,control=a,candidate=b,delta=b-a,
                            low=lo/100,high=hi/100,point_gate=b>=a if metric=="precision" else b>a))
        table(dest/"contrast.tsv",contrast)
        write(dest/"bootstrap.json",intervals)
    if code!=sealed():
        raise ValueError("Rule changed during evaluation")
    write(dest/"verified.json",dict(dataset="ygob",job=os.environ["SLURM_JOB_ID"],clock=clock,
          source=digest(__file__),cpus=task_cpus(),binding=code,transfer=digest(method.__file__),
          application=digest(root/"verified.json"),projection=record,
          files={p.name:digest(p) for p in dest.iterdir() if p.is_file()}))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1])
