"""R588. Locked replication of the R580 challenge, not held-out evidence."""
import os
import sys
import time

import numpy as np

import influence_review as ir
import simulate_coalescence as sim
from common import HERE,REC,digest,equivalent,read,timed,write
from panel import rows
from partial_review import source
from report import table

tr = ir.study


def lock():
    code,stamps = sim.lock()
    job, = rows(HERE/"R587_jobs.tsv")
    parent = REC/"results/R587-dev"
    data = source(parent,job["sha256"])
    if (data["code"]!=digest(sim.__file__) or data["stamps"]!=stamps or code!=data["policies"]
            or code!={"seq":"drop.local.path.either.any"} or tr.CODES["cheap"]!="targeted.drop.only.all"):
        raise ValueError("Different nomination")
    strata = list(rows(parent/"strata.tsv"))
    if (len(strata)!=14 or not all(v["passed"]=="True" for v in strata)
            or {v["stage"] for v in strata if int(v["active"])}!={"dev","validation"}):
        raise ValueError("Prior gate failed")
    return code["seq"],job["sha256"]


def evaluate(g,cheap,proposed,sp,target,prior):
    if not (tr.ti.stable(proposed,g).all() and tr.ti.stable(cheap,proposed).all()):
        raise ValueError("Not a subset of prior additions")
    old = tr.histories.partition(g,sp)
    x,y = np.array(sorted(target),np.int64).T
    numbers = ir.metrics(g,sp,x,y)
    if any(abs(float(prior[k])-v)>1e-13 for k,v in numbers.items()):
        raise ValueError("Incorrect control")
    results = {}
    for name,after in (("cheap",cheap),("guard",proposed)):
        delta = tr.contrast(old,tr.histories.partition(after,sp),target)
        reread = ir.metrics(after,sp,x,y)
        if any(abs(v-delta[k])>1e-13 for k,v in reread.items()):
            raise ValueError("Disagreement between enumeration and products")
        results[name] = delta
    return results


def one(code,root,dest,archive,receipt,info,control,n):
    ids,sp,g,seq,h,length = tr.prior(root,dest)
    if len(np.unique(sp))!=n:
        raise ValueError("Different taxa")
    initial,hits,cost = sim.si.signals("targeted",root,seq,sp,length,h,None)
    start,cpu = time.monotonic(),time.process_time()
    new,offered,accepted = sim.recover(code,"seq",sp,g,seq,seq,initial,hits)
    wall,compute = time.monotonic()-start,time.process_time()-cpu
    np.savez_compressed(dest/"groups.npz",control=g,guard=new)
    if digest(archive)!=receipt["projection"] or digest(info["truth"])!=info["truth_sha256"]:
        raise ValueError("Untrusted placement or labels")
    with np.load(archive) as f, np.load(dest/"groups.npz") as saved:
        if not equivalent(f["control"],g) or not np.array_equal(saved["control"],g):
            raise ValueError("Different control partition")
        parent = f["cheap"]
        challenger = saved["guard"]
    data = read(info["truth"])
    target = {tuple(sorted((ids[x],ids[y]))) for x,y in data["ortholog_pairs"]}
    if len(target)!=data["ortholog_pair_count"]:
        raise ValueError("Invalid truth")
    results = evaluate(g,parent,challenger,sp,target,control)
    if any(abs(float(receipt[k])-results["cheap"][k])>1e-13 for k in
           ("d_tp","d_fp","d_f1","d_recall","d_precision")):
        raise ValueError("Prior projection changed")
    for name,delta in results.items():
        yield dict(taxa=n,condition=control["condition"],seed=int(control["seed"]),
               policy=name,**delta,novel=cost["novel"],tested=cost["tested"],cost=cost["search_cpu"],
               projection_cpu=compute if name=="guard" else float(receipt["project_cpu"]),
               projection_wall=wall if name=="guard" else float(receipt["project_wall"]),
               offered=offered,accepted=accepted if name=="guard" else offered,
               projection=digest(dest/"groups.npz") if name=="guard" else receipt["projection"])


def verdict(records,summaries):
    guard = [r for r in summaries if r["policy"]=="guard"]
    if len(guard)!=4 or {(r["taxa"],r["condition"]) for r in guard}!={
           (n,c) for n in (24,40) for c in ("turnover","divergent_turnover")}:
        raise ValueError("Incomplete stress conditions")
    active = [len({r["seed"] for r in records if r["policy"]=="guard" and
                   r["taxa"]==n and r["d_tp"]+r["d_fp"]>0}) for n in (24,40)]
    return dict(active24=active[0],active40=active[1],passed=sum(int(r["passed"]) for r in guard),
                advance=all(r["passed"] for r in guard) and min(active)>=2)


def run(dest):
    tr.ti.validate()
    code,stamp = lock()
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
                raise ValueError("Changed control panel")
            for ctl in rows(folder/"attempts.tsv"):
                name = ctl["case"]
                prior = scores.pop((ctl["seed"],ctl["condition"]))
                if digest(folder/name/"audit.json")!=ctl["audit"] or ctl["status"]!="complete":
                    raise ValueError("Different audit")
                with timed(clock,name):
                    results.extend(one(code,folder/name,dest/name,base/name/"groups.npz",
                                   prior,items.pop(name),ctl,n))
        if scores:
            raise ValueError("Missing score")
    if len(results)!=80 or len(clock)!=40 or lock()!=(code,stamp):
        raise ValueError("Incomplete stress test")
    summary = list(ir.summarize(results))
    table(dest/"cases.tsv",results)
    table(dest/"intervals.tsv",summary)
    table(dest/"decision.tsv",[dict(rule=code,**verdict(results,summary))])
    write(dest/"verified.json",dict(dataset="dev",job=os.environ["SLURM_JOB_ID"],
          clock=clock,code=digest(__file__),parent=stamp,prior=parents,
          files={p.name:digest(p) for p in dest.glob("*.tsv")}))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1])
