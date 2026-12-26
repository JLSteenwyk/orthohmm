"""R442. Join only independently non-decreasing, positively supported components."""
from collections import defaultdict
import os
import sys

import numpy as np

import contrast_score as study
from common import HERE,REC,digest,write,timed
from panel import rows
from partial_review import source
from reference import Dataset
from report import table
from scores import Outcome,group_stats,fragmentation
from screen_combine import cache
from screen_inparalogs import addition


def choose(screen,data):
    details = defaultdict(dict)
    for r in data:
        code = r["experiment"]
        if r["endpoint"] in details[code]:
            raise ValueError("Repeated contrast")
        details[code][r["endpoint"]] = r
    entries = []
    for x in screen:
        label = x["experiment"]
        suffix = label.split(":")[1]
        if suffix=="none" or x["point_gate"]!="True":
            continue
        _,n,kind = suffix.split(".")
        if kind=="veto" or int(n)<1:
            continue
        studies = details[label]
        if not {"VGNC","SwissTrees","TreeFam-A"}<=set(studies):
            raise ValueError("Incomplete QfO")
        if any(float(r["vs_selected_delta_"+m])<0. for r in studies.values()
               for m in ("precision","recall","f1")):
            continue
        size = {r["dataset"]:int(r["extra_pairs"]) for r in studies.values()}
        if any(size[r["dataset"]]!=int(r["extra_pairs"]) for r in studies.values()):
            raise ValueError("Unequal change")
        entries.append((-float(x["mean_F1"]),-int(n),sum(size.values()),label))
    if not entries:
        raise ValueError("No eligible contrast")
    return min(entries)[-1]


def lock():
    study.study.method.validate()
    fixed = {}
    for key,tag in (("external","R441"),("internal","R441i")):
        choices = list(rows(HERE/(tag+"_screen.tsv")))
        selected = list(rows(HERE/(tag+"_scores.tsv")))
        samples = set()
        for job in rows(HERE/(tag+"_jobs.tsv")):
            d = job["dataset"]
            samples.add(d)
            path = REC/f"results/{tag}-{d}"
            stamp = source(path,job["sha256"])
            body = list(rows(path/"scores.tsv"))
            flat = [r for r in selected if r["dataset"]==d]
            if (stamp["input"]!=study.study.inputs(d) or stamp["code"]!=digest(study.__file__)
                    or stamp["method"]!=digest(study.study.__file__) or stamp["inside"]!=(key=="internal")
                    or len(flat)!=len(body)
                    or any(any(r[k]!=v for k,v in original.items()) for r,original in zip(flat,body))):
                raise ValueError("Changed trial")
        if samples!=({"qfo"} if key=="internal" else {"ob","three","qfo"}):
            raise ValueError("Missing datasets")
        fixed[key] = choose(choices,selected)
    return fixed


def select(g,sp,z,label):
    mask, = (m for tag,m in study.external_rules(z) if tag==label)
    order = study.policy.rank(z)
    keys = z["keys"]
    state = study.policy.merge.inventory(g,sp,keys)
    return study.policy.merge.selected(g,keys,state,order[mask[order]],4)


def internal(z,label):
    mask, = (m for tag,m in study.internal_rules(z) if tag==label)
    return z["keys"][mask]


def run(name,dest):
    policy = lock()
    dest.mkdir()
    clock = {}
    with timed(clock,"setup"):
        d = Dataset(name)
        base = cache(d,"R135","phy")
        g,native = base["groups"],base["keys"]
        controls = study.policy.controls(d)[-1]["phy"]
    with timed(clock,"decide"):
        z = study.study.external(d,base)
        new,first,count = select(g,d.sp,z,policy["external"])
        second = internal(study.study.internal(d,base),policy["internal"]) if name=="qfo" else first[:0]
        extra = study.fixed.check(g,new,d.sp,native,first,second)
        np.savez_compressed(dest/"candidate.npz",groups=new,external=first,internal=second)
    with timed(clock,"verify"):
        stats = group_stats(new,d.sp)
        if stats["groups"]!=len(np.unique(g))-count:
            raise ValueError("Different union count")
        records = []
        for r,b in zip(d.refs,controls,strict=True):
            before = Outcome(r,pairs=native) if r.qfo else Outcome(r,groups=g)
            one = addition(r,before,first) if r.qfo else Outcome(r,groups=new)
            study.fixed.reproduce(("R441",policy["external"]),r,one,len(first))
            if r.qfo:
                two = addition(r,before,second)
                study.fixed.reproduce(("R441i",policy["internal"]),r,two,len(second))
                out = Outcome(r,pairs=np.sort(np.r_[native,extra]))
                expected = addition(r,one,second)
                if out.fp!=expected.fp or not np.array_equal(out.pred,expected.pred):
                    raise ValueError("Not disjoint")
            else:
                out = one
            records.append(dict(mode="phy",experiment="site",endpoint=r.name,**out.summary,**out.change(b),
                    **stats,**fragmentation(r,new),joins=count,first=len(first),second=len(second) if r.qfo else None,
                    native=len(native)+len(extra) if r.qfo else None,extra_pairs=len(extra) if r.qfo else None,
                    **{"vs_selected_"+k:v for k,v in out.change(before).items()}))
        table(dest/"scores.tsv",records)
    write(dest/"verified.json",dict(dataset=name,job=os.environ["SLURM_JOB_ID"],clock=clock,lock=policy,
              code=digest(__file__),input=study.study.inputs(d.name),files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
