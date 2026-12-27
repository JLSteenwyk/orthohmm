"""R710. Which evidence channels contribute the changes within paired synteny tracks?"""
import os
import sys

import numpy as np

import evidence_channels as evidence
import synteny_check as check
from common import HERE, REC, WORKING, digest, read, task_cpus, timed, write
from panel import rows
from report import table
from tier_report import states


def bins(keys,code,probe,subset,mask):
    signs = probe["positive"]
    yes = evidence.contains(np.sort(probe["keys"][mask & signs]),keys)
    no = evidence.contains(np.sort(probe["keys"][mask & ~signs]),keys)
    return [dict(r,directions=str(r["directions"])) for r in
            evidence.annotate(dict(subset=subset),code,yes,no)]


def audit(ds,folder,now):
    source, = (r for r in rows(HERE/"R510_jobs.tsv") if r["dataset"]==ds)
    meta = check.prior(folder,source["sha256"])
    check.prior(REC/f"results/R506-{ds}",meta["source"])
    if meta["code"]!=digest(check.trial.__file__):
        raise ValueError("Different transfer operator")
    arr = dict(np.load(folder/"decisions.npz"))
    ids,owners,n = check.rebuild(ds,arr)
    tags,proofs,inputs = [],[],[]
    for arm,alias in (("original","control"),("recovery","recovery")):
        r, = (v for v in rows(folder/"sources.tsv") if v["arm"]==arm and v["mode"]=="phy")
        base = REC/"results"/r["run"]
        if check.check_output(r,ids,owners,arr)!=0:
            raise ValueError("Duplicate calls")
        names = (base/"out"/WORKING/"high_sensitivity_checkpoint/gene_names.txt").read_text().splitlines()
        if tuple(names)!=tuple(ids) or any(i!=j for i,j in enumerate(ids.values())):
            raise ValueError("Different input index")
        result = evidence.catalog(base,ids,owners,arm=="recovery")
        keys,levels,proof = result
        if not np.array_equal(keys,arr[arm+"_phy_native_pairs"]) or proof["search"]!=r["hits"]:
            raise ValueError("Different evidence")
        tags.append(result)
        proofs.append(dict(arm=alias,pillars=n,**proof))
        inputs.append(base)
    keys,code = evidence.pair_table(*tags,inputs[0],len(ids))
    result = []
    for subset,mask in check.trial.masks(arr):
        counts = bins(keys,code,arr,subset,mask)
        totals = states(counts,*proofs)
        row, = (r for r in rows(folder/"scores.tsv") if (r["arm"],r["mode"],r["endpoint"],r["subset"],r["scope"])
                ==("recovery","phy","native",subset,"pooled"))
        if any(v!=int(row[k]) for k,v in totals.items()) or int(row["n"])!=mask.sum():
            raise ValueError("Inconsistent transitions")
        result.extend(counts)
    table(now/"proof.tsv",proofs)
    table(now/"bins.tsv",result)
    return source["sha256"]


def run(ds):
    if task_cpus()!=1 or ds not in ("plant","fish"):
        raise ValueError("Unexpected transfer")
    dest = REC/f"results/R710b-{ds}"
    dest.mkdir()
    timing = {}
    with timed(timing,"audit"):
        parent = audit(ds,REC/f"results/R510-{ds}",dest)
    write(dest/"verified.json",dict(dataset=ds,job=os.environ["SLURM_JOB_ID"],script=digest(__file__),
          evidence=digest(evidence.__file__),parent=parent,clock=timing,
          files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1])
