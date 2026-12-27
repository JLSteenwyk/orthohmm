"""R608. Re-run the exposed 24/40-taxon challenge with the sole R607 nomination."""
import os
import sys

import numpy as np

import relay_exposure as rule
import transfer_coalescence as previous
from common import HERE, REC, digest, equivalent, read, timed, write
from panel import rows
from partial_review import source
from report import table

tr,ir = previous.tr,previous.ir


def lock():
    scope, = rows(HERE/"R607_jobs.tsv")
    parent = REC/"results/R607-dev"
    data = source(parent,scope["sha256"])
    if data["code"]!=digest(rule.__file__) or data["policy"]!=rule.CODE or data["stamps"]!=rule.lock():
        raise ValueError("Not the exposed nomination")
    checks = list(rows(parent/"strata.tsv"))
    if (len(checks)!=14 or not all(r["passed"]=="True" for r in checks)
       or {r["stage"] for r in checks if int(r["active"])}!={"dev","validation"}):
        raise ValueError("Prior check failed")
    return scope["sha256"]


def evaluate(g,cheap,proposed,sp,target,control):
    if not tr.ti.stable(proposed,g).all():
        raise ValueError("Lost prior calls")
    old = tr.histories.partition(g,sp)
    x,y = np.array(sorted(target),np.int64).T
    if any(abs(float(control[k])-v)>1e-13 for k,v in ir.metrics(g,sp,x,y).items()):
        raise ValueError("Changed base")
    result,pairs = {},{}
    for name,new in (("cheap",cheap),("guard",proposed)):
        changed = tr.histories.partition(new,sp)
        delta = tr.contrast(old,changed,target)
        if any(abs(delta[k]-v)>1e-13 for k,v in ir.metrics(new,sp,x,y).items()):
            raise ValueError("Product count mismatch")
        pairs[name] = changed-old
        result[name] = delta
    shared = pairs["guard"] & pairs["cheap"]
    return result,len(shared&target),len(shared-target)


def one(root,dest,archive,prior,info,control,n):
    ids,sp,g,seq,h,length = tr.prior(root,dest)
    if len(np.unique(sp))!=n:
        raise ValueError("Wrong sample")
    new,cost = rule.predict(root,g,sp,length,h,seq,seq)
    np.savez_compressed(dest/"groups.npz",control=g,guard=new)
    if digest(archive)!=prior["projection"] or digest(info["truth"])!=info["truth_sha256"]:
        raise ValueError("Stale challenge")
    with np.load(archive) as f, np.load(dest/"groups.npz") as saved:
        if not equivalent(f["control"],g) or not np.array_equal(saved["control"],g):
            raise ValueError("Changed groups")
        cheap,proposed = f["cheap"],saved["guard"]
    truth = read(info["truth"])
    target = {tuple(sorted((ids[x],ids[y]))) for x,y in truth["ortholog_pairs"]}
    if len(target)!=truth["ortholog_pair_count"]:
        raise ValueError("Repeated targets")
    result,common_tp,common_fp = evaluate(g,cheap,proposed,sp,target,control)
    if any(abs(float(prior[k])-result["cheap"][k])>1e-13 for k in
           ("d_tp","d_fp","d_f1","d_precision","d_recall")):
        raise ValueError("Changed earlier control")
    for name,delta in result.items():
        yield dict(taxa=n,condition=control["condition"],seed=int(control["seed"]),
            policy=name,**delta,shared_tp=common_tp,shared_fp=common_fp,
            novel=cost["relay_novel"] if name=="guard" else 0,
            tested=cost["relay_tested"] if name=="guard" else 0,
            cost=cost["relay_cpu"] if name=="guard" else 0.,
            projection_cpu=cost["projection_cpu"] if name=="guard" else float(prior["project_cpu"]),
            projection_wall=cost["projection_wall"] if name=="guard" else float(prior["project_wall"]),
            projection=digest(dest/"groups.npz") if name=="guard" else prior["projection"])


def run(dest):
    tr.ti.validate()
    stamp = lock()
    dest.mkdir()
    results,parents,clock = [],{},{}
    for job in rows(HERE/"R580_jobs.tsv"):
        tag = job["dataset"]
        base = REC/f"results/R580-{tag}"
        parent = source(base,job["sha256"])
        parents[tag] = job["sha256"]
        scores = {(r["seed"],r["condition"]):r for r in rows(base/"cases.tsv") if r["policy"]=="cheap"}
        for n in (24,40):
            folder,sha,items = tr.histories.parent(int(tag[1:]),n)
            if sha!=parent["parents"][str(n)]:
                raise ValueError("Changed controls")
            for ctl in rows(folder/"attempts.tsv"):
                name = ctl["case"]
                prior = scores.pop((ctl["seed"],ctl["condition"]))
                if digest(folder/name/"audit.json")!=ctl["audit"] or ctl["status"]!="complete":
                    raise ValueError("Different audit")
                with timed(clock,name):
                    results.extend(one(folder/name,dest/name,base/name/"groups.npz",
                                   prior,items.pop(name),ctl,n))
        if scores:
            raise ValueError("Lost challenge")
    if len(results)!=80 or len(clock)!=40 or lock()!=stamp:
        raise ValueError("Incomplete challenge")
    summary = list(ir.summarize(results))
    table(dest/"cases.tsv",results)
    table(dest/"intervals.tsv",summary)
    table(dest/"decision.tsv",[dict(rule=rule.CODE,**previous.verdict(results,summary))])
    write(dest/"verified.json",dict(dataset="dev",job=os.environ["SLURM_JOB_ID"],clock=clock,
          code=digest(__file__),parent=stamp,prior=parents,files={p.name:digest(p) for p in dest.glob("*.tsv")}))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1])
