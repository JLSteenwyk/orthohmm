"""R560: conditional upper bounds and a cross-pipeline diagnostic, never a predictor."""
import os
import sys

import numpy as np

from common import HERE, REC, digest, read, timed, write, task_cpus
from join_support import components
from panel import rows
from reference import Dataset
from report import table
from scores import Outcome
from screen_combine import cache
import tree_transfer as transfer


def connected(*layers):
    """The join of partitions without relying on labels being representative IDs."""
    n = len(layers[0])
    ix = np.arange(n)
    result = ix
    for labels in layers:
        if len(labels)!=n:
            raise ValueError("Different gene sets")
        first = transfer.canonical(labels)
        result = components(n,np.r_[ix,ix],np.r_[first,result],np.ones(2*n,bool))
    if any(not np.array_equal(result,result[transfer.canonical(x)]) for x in layers):
        raise ValueError("Lost a layer")
    return result


def available(r,current,competitor,mask):
    """Give every possible true contact for free, even incompatible ones."""
    if current.ref is not r or competitor.ref is not r or mask.dtype!=bool or mask.shape!=r.positive.shape:
        raise ValueError("Different endpoints")
    only = competitor.tp & ~current.tp
    gain = mask & r.eligible & r.positive & ~current.tp
    keep = Outcome(r,pred=current.pred|gain,fp=current.fp)
    perfect = Outcome(r,pred=current.tp|gain,fp=set())
    if (not np.array_equal(keep.tp,perfect.tp) or perfect.score[2]<keep.score[2]
            or keep.score[2]<current.score[2]):
        raise ValueError("Nonmonotone optimistic gain")
    return dict(endpoint=r.name,initial=current.summary["fn"],available=int(gain.sum()),
                of_only=int(only.sum()),available_of_only=int((gain&only).sum()),
                unavailable_of_only=int((~gain&only).sum()),remaining=keep.summary["fn"],
                actual=current.score[2],retain_p=keep.score[0],recall=keep.score[1],
                retain_f=keep.score[2],remove_all_p=perfect.score[0],remove_all_f=perfect.score[2],
                additional_recall=keep.score[1]-current.score[1],
                delta_with_fp=keep.score[2]-current.score[2],delta_no_fp=perfect.score[2]-current.score[2])


def substrate(own,can,pre,calibrated,external):
    one = np.arange(len(own))
    yield "none",(one,)
    yield "membership",(own,)
    yield "candidate",(can,)
    yield "membership_or_candidate",(own,can)
    yield "closure",(connected(own,can),)
    for name,layer in (("pre",pre),("calibrated",calibrated),("external",external)):
        yield name+"_only",(layer,)
        yield name+"_or_both",(own,can,layer)
        yield name+"_closure",(connected(own,can,layer),)
    yield "all_internal",(connected(own,can,pre,calibrated),)
    yield "all_eligible",(np.zeros(len(own),np.int64),)


def cross_endpoint(r,original,of,data,can,guide,rule,allocation,score):
    mode = rule+"_filtered" if r.qfo else "groups"
    pick = (r.name,guide,mode)
    prior = allocation[pick]
    raw = score[pick]
    after = Outcome(r,pairs=data[mode]) if r.qfo else Outcome(r,groups=data["groups"])
    change = after.change(original)
    source = dict(**after.summary,**change)
    if any(float(raw[k])!=v for k,v in source.items() if v is not None):
        raise ValueError("R516 score mismatch")
    only = of.tp & ~original.tp
    outside = only & ~(r.eligible & (can[r.x]==can[r.y]))
    credit = only & after.tp
    drop = original.tp & ~after.tp
    if (int(prior["n"])!=int(only.sum()) or int(prior["retained"])!=int(credit.sum())
            or int(prior["in_candidate"])!=int((credit & ~outside).sum())
            or int(prior["candidate"])!=int((only & ~outside).sum())):
        raise ValueError("R516 allocation mismatch")
    return dict(endpoint=r.name,guide=guide,rule=rule,product=mode,of_only=int(only.sum()),
              outside=int(outside.sum()),outside_share=float(outside.sum()/only.sum()) if only.any() else None,
              recovered=int(credit.sum()),recovered_outside=int((credit & outside).sum()),
              lost_shared=int((drop & of.tp).sum()),lost_oh_only=int((drop & ~of.tp).sum()),
              **source)


def run(ds,dest):
    transfer.cross.source.validate()
    if task_cpus()!=1:
        raise ValueError("One CPU audit")
    dest.mkdir()
    clock = {}
    with timed(clock,"load"):
        d = Dataset(ds)
        label,fg,hg = ("R516b","R515b","R517b") if ds=="qfo" else ("R516c","R515","R517")
        path,proof,target = transfer.checked(ds,label,transfer.__file__)
        if label=="R516c":
            old = REC/f"results/R516-{ds}"
            rows_old, = (r for r in rows(HERE/"R516_jobs.tsv") if r["dataset"]==ds)
            if (rows_old["sha256"]!=digest(old/"verified.json")
                    or proof["files"]!=read(old/"verified.json")["files"]
                    or any(digest(old/f)!=h for f,h in proof["files"].items())):
                raise ValueError("Replayed results not identical to original R516")
        found,ctrl,_ = transfer.controls(d)
        _,sets,stamps = transfer.predictions(d,found,fg,hg)
        if proof["source"]!=stamps or proof["controls"]!=digest(HERE/"R330_scores.tsv"):
            raise ValueError("Reference inputs changed")
        group = cache(d,"R135","phy")["groups"]
        candidate = d.groups("candidate")
        pre = REC/f"results/R001-{ds}/pre_refine.npy"
        if digest(pre)!=read(pre.parent/"replay.json")["files"][pre.name]:
            raise ValueError("Changed first clustering")
        calibrated = cache(d,"R543","roster")["block"]
        external = found["OF3_MCL"]
        cohort = list(rows(path/"allocation.tsv"))
        prior = {(r["endpoint"],r["guide"],r["mode"]):r for r in cohort if r["scope"]=="OF_only"}
        scores = {(r["endpoint"],r["guide"],r["mode"]):r for r in rows(path/"scores.tsv")
                  if r["control"]=="R135_phy"}
    with timed(clock,"ceilings"):
        out = []
        for name,layers in substrate(group,candidate,np.load(pre),calibrated,external):
            for ref in d.refs:
                original,of = ctrl[ref.name]["phy"]
                mask = np.logical_or.reduce([v[ref.x]==v[ref.y] for v in layers])
                entry = available(ref,original,of,mask)
                if (entry["available_of_only"]+entry["unavailable_of_only"]!=entry["of_only"]
                        or entry["available"]+entry["remaining"]!=entry["initial"]
                        or (name=="external_only" and entry["unavailable_of_only"])
                        or (name=="membership" and not ref.qfo and entry["available"])):
                    raise ValueError("Contradictory contact")
                out.append(dict(layer=name,**entry))
        table(dest/"bounds.tsv",out)
    with timed(clock,"guide"):
        result = []
        for ref in d.refs:
            original,of = ctrl[ref.name]["phy"]
            for guide,data in sets.items():
                for rule in ("reference","guarded"):
                    result.append(cross_endpoint(ref,original,of,data,candidate,guide,rule,prior,scores))
        table(dest/"counterfactual.tsv",result)
    write(dest/"verified.json",dict(dataset=ds,job=os.environ["SLURM_JOB_ID"],clock=clock,
          code=digest(__file__),control=target,pre=digest(pre),ctx=digest(REC/f"results/R543-{ds}/roster.npz"),
          files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
