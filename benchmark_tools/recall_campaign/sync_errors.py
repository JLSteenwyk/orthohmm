"""R623. Matched errors of the locked contact projection; not a selection step."""
import os
import sys

import numpy as np
import influence_errors as err
from common import HERE, REC, WORKING, digest, equivalent, read, timed, write
from panel import rows
from partial_review import source
from report import table
import sync_transfer as challenge

study = challenge.trial


def comparison(g,sp,family,truth,arms,results):
    names = ("relay","sync")
    if set(arms)!=set(names):
        raise ValueError("Challenge arms missing")
    active, selected = {}, []
    for name in names:
        additions = set()
        for item,links in err.parts(g,arms[name],sp,family,truth):
            if not links.isdisjoint(additions):
                raise ValueError("Overlapping additions")
            additions.update(links)
            if name=="sync":
                selected.append(item)
        tp,fp = additions & truth,additions - truth
        if (len(tp)!=int(results[name]["d_tp"]) or len(fp)!=int(results[name]["d_fp"])):
            raise ValueError("Wrong increment")
        active[name] = tp,fp
    a,b = active.values()
    return selected, dict(relay_tp=len(a[0]),relay_fp=len(a[1]),sync_tp=len(b[0]),sync_fp=len(b[1]),
                          shared_tp=len(a[0]&b[0]),shared_fp=len(a[1]&b[1]),
                          within=sum(i["within"] for i in selected),
                          between=sum(i["between"] for i in selected),
                          largest=max((v["within"]+v["between"] for v in selected),default=0))


def bind(root,truth):
    cp = root/"out"/WORKING/"high_sensitivity_checkpoint"
    ids = {v:i for i,v in enumerate((cp/"gene_names.txt").read_text().splitlines())}
    sp = np.load(cp/"gene_to_species.npy")
    family = {ids[x]:k for k,a in truth["families"].items() for x in a}
    target = {tuple(sorted((ids[x],ids[y]))) for x,y in truth["ortholog_pairs"]}
    if len(family)!=len(ids) or len(ids)!=len(sp) or len(target)!=len(truth["ortholog_pairs"]):
        raise ValueError("Wrong reference universe")
    return sp, family, target


def small(folder):
    trial = study.trial
    misses = {(r["stage"],r["condition"],int(r["seed"])):r for r in rows(folder/"cases.tsv")
              if int(r["added_fp"])}
    records = []
    for stage,root,r in trial.sim_cases():
        case = (stage,r["condition"],int(r["seed"]))
        if case not in misses:
            continue
        evidence = misses.pop(case)
        name,truth,*_ = trial.case_inputs(r,stage)
        allotted,family,target = bind(root/name/"seq",truth)
        pre, arms, sp, lengths, h, keys = trial.simulated(r,stage,root)
        if (not np.array_equal(sp,allotted) or
            {divmod(int(k),len(sp)) for k in keys}!=target):
            raise ValueError("Invalid simulated roster")
        primary,can,_,_ = arms["seq"]
        plan = trial.rec.RecoveryPlan.prepare(sp,pre,can,lengths,h,phylogenetic=False)
        combined,_ = plan.recover(primary)
        g = study.ti.compact(trial.cores.separate_cores(combined,sp,h))
        new,_ = study.predict(g,sp,primary,h)
        match = study.sr.sync.anchor(sp,h,.15)
        errors = hits = 0
        for item,links in err.parts(g,new,sp,family,target):
            hits += len(links&target)
            errors += len(links-target)
            seeded = {(x,y) for x,y in links if match[x,sp[y]]==y}
            records.append(dict(stage=stage,condition=case[1],seed=case[2],**item,
              anchor_tp=len(seeded&target),anchor_fp=len(seeded-target)))
        if errors!=int(evidence["added_fp"]) or hits!=int(evidence["added_tp"]):
            raise ValueError("Small-case disagreement")
    if misses or not records:
        raise ValueError("Incomplete small audit")
    return records


def run(dest):
    study.ti.validate()
    dest.mkdir()
    clock, proof, scores, folders = {}, {}, {}, {}
    for name,run in (("small","R621"),("relay","R608"),("sync","R622")):
        folder = REC/f"results/{run}-dev"
        record, = rows(HERE/(run+"_jobs.tsv"))
        proof[name] = record["sha256"]
        meta = source(folder,record["sha256"])
        if name=="small":
            with timed(clock,"small"):
                table(dest/"exposure.tsv",small(folder))
            continue
        folders[name] = folder
        scores[name] = {r["condition"]+"_"+r["seed"]:r for r in rows(folder/"cases.tsv")
                         if r["policy"]=="guard"}
    if meta["code"]!=digest(challenge.__file__) or meta["parent"]!=proof["small"]:
        raise ValueError("Unrecognized larger-case source")
    joins, summary = [], []
    for tag,receipt in meta["prior"].items():
        parent = source(REC/f"results/R580-{tag}",receipt)
        for n in (24,40):
            root,sha,items = err.tr.histories.parent(int(tag[1:]),n)
            if parent["parents"][str(n)]!=sha:
                raise ValueError("Changed simulation")
            for ctl in rows(root/"attempts.tsv"):
                case = ctl["case"]
                with timed(clock,case):
                    info = items[case]
                    if digest(info["truth"])!=info["truth_sha256"] or digest(root/case/"audit.json")!=ctl["audit"]:
                        raise ValueError("Changed truth")
                    sp,family,truth = bind(root/case,read(info["truth"]))
                    arms,prior,results = {},None,{}
                    for name,folder in folders.items():
                        archive = folder/case/"groups.npz"
                        ref = scores[name].pop(case)
                        if digest(archive)!=ref["projection"]:
                            raise ValueError("Altered challenge output")
                        with np.load(archive) as f:
                            if prior is not None and not equivalent(prior,f["control"]):
                                raise ValueError("Different prior")
                            prior = f["control"]
                            arms[name] = f["guard"]
                        results[name] = ref
                    detail,counts = comparison(prior,sp,family,truth,arms,results)
                    flags = dict(taxa=n,condition=ctl["condition"],seed=ctl["seed"])
                    joins.extend(dict(**flags,**item) for item in detail)
                    summary.append(dict(**flags,**counts))
    if any(scores.values()) or len(summary)!=40:
        raise ValueError("Missing histories")
    table(dest/"joins.tsv",joins)
    table(dest/"summary.tsv",summary)
    write(dest/"verified.json",dict(dataset="audit",job=os.environ["SLURM_JOB_ID"],clock=clock,
          code=digest(__file__),parents=proof,method=digest(err.__file__),
          files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1])
