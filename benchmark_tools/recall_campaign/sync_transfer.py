"""R622. Confirm the locked R619 choice against exposed larger histories."""
import os
import sys

import numpy as np

from common import HERE, REC, digest, equivalent, read, timed, write
from panel import rows
from partial_review import source
import relay_challenge as stress
from report import table
import sync_exposure as trial

tr = stress.tr


def lock():
    record, = rows(HERE/"R621_jobs.tsv")
    base = REC/"results/R621-dev"
    prior = source(base,record["sha256"])
    if (prior["code"]!=digest(trial.__file__) or prior["sources"]!=trial.verify()
          or not prior["advance"] or not trial.passed(list(rows(base/"strata.tsv")))
          or prior["policy"]!=trial.RULE):
        raise ValueError("Unqualified rule")
    return record["sha256"]


def one(root,dest,control,info,old,reference,n):
    ids,sp,g,seq,h,_ = tr.prior(root,dest)
    if len(np.unique(sp))!=n:
        raise ValueError("Wrong panel")
    predicted,cost = trial.predict(g,sp,seq,h)
    np.savez_compressed(dest/"groups.npz",control=g,guard=predicted)
    if digest(old)!=reference["projection"] or digest(info["truth"])!=info["truth_sha256"]:
        raise ValueError("Changed reference")
    with np.load(old) as f, np.load(dest/"groups.npz") as model:
        if not equivalent(f["control"],g) or not np.array_equal(model["control"],g):
            raise ValueError("Control changed")
        cheap,proposal = f["cheap"],model["guard"]
    truth = read(info["truth"])
    target = {tuple(sorted((ids[x],ids[y]))) for x,y in truth["ortholog_pairs"]}
    if len(target)!=truth["ortholog_pair_count"]:
        raise ValueError("Inconsistent target")
    result,tp,fp = stress.evaluate(g,cheap,proposal,sp,target,control)
    if any(abs(float(reference[k])-result["cheap"][k])>1e-13 for k in
            ("d_tp","d_fp","d_precision","d_recall","d_f1")):
        raise ValueError("Different prior outcomes")
    for name,delta in result.items():
        yield dict(taxa=n,condition=control["condition"],seed=int(control["seed"]),policy=name,
            **delta,shared_tp=tp,shared_fp=fp,novel=0,tested=0,cost=0.,
            offers=cost["offers"] if name=="guard" else "NA",admitted=cost["admitted"] if name=="guard" else "NA",
            projection_cpu=cost["projection_cpu"] if name=="guard" else float(reference["project_cpu"]),
            projection_wall=cost["projection_wall"] if name=="guard" else float(reference["project_wall"]),
            projection=digest(dest/"groups.npz") if name=="guard" else reference["projection"])


def run(dest):
    tr.ti.validate()
    stamp = lock()
    dest.mkdir()
    result,parents,clock = [],{},{}
    for job in rows(HERE/"R580_jobs.tsv"):
        label = job["dataset"]
        base = REC/f"results/R580-{label}"
        parent = source(base,job["sha256"])
        parents[label] = job["sha256"]
        controls = {(r["seed"],r["condition"]):r for r in rows(base/"cases.tsv") if r["policy"]=="cheap"}
        for n in (24,40):
            folder,sha,items = tr.histories.parent(int(label[1:]),n)
            if sha!=parent["parents"][str(n)]:
                raise ValueError("Changed panel")
            for ctl in rows(folder/"attempts.tsv"):
                name = ctl["case"]
                if digest(folder/name/"audit.json")!=ctl["audit"] or ctl["status"]!="complete":
                    raise ValueError("Invalid case")
                prior = controls.pop((ctl["seed"],ctl["condition"]))
                with timed(clock,name):
                    result.extend(one(folder/name,dest/name,ctl,items.pop(name),base/name/"groups.npz",prior,n))
        if controls:
            raise ValueError("Missing replicate")
    if len(result)!=80 or len(clock)!=40 or lock()!=stamp:
        raise ValueError("Incomplete panel")
    summary = list(stress.ir.summarize(result))
    table(dest/"cases.tsv",result)
    table(dest/"intervals.tsv",summary)
    table(dest/"decision.tsv",[dict(rule=trial.RULE,**stress.previous.verdict(result,summary))])
    write(dest/"verified.json",dict(dataset="dev",job=os.environ["SLURM_JOB_ID"],clock=clock,
          code=digest(__file__),parent=stamp,prior=parents,files={p.name:digest(p) for p in dest.glob("*.tsv")}))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1])
