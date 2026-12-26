"""R398/R399. Descriptive failure attribution after rejection, never proposal selection."""
from collections import Counter, defaultdict
import os
import sys
from unittest.mock import patch

import numpy as np
# Load the recall marker definitions before the speed-replay helpers.
import context_replication as replica
import burst_errors as events
import rival_yeast as yeast
from common import ARCHIVE, HERE, PHY, REC, WORKING, digest, frozen, read, timed, write
from panel import rows
from partial_review import source
from report import table
from reference import native_pairs
from ygob_attribution import concentration


def bound(tag, cohort):
    p = REC / f"results/{tag}-{cohort}"
    record, = (r for r in rows(HERE/(tag+"_jobs.tsv")) if r["dataset"]==cohort)
    source(p,record["sha256"])
    return p,record["sha256"]


def histories(dest):
    prior,receipt = bound("R367","replica")
    if all(r["eligible"]=="True" for r in rows(prior/"gate.tsv")):
        raise ValueError("Expected rejection")
    targets = {(r["case"],r["block"]):r for r in rows(prior/"scores.tsv") if r["endpoint"]=="native"}
    calls = []
    for record in rows(prior/"attempts.tsv"):
        if record["status"]!="complete":
            raise ValueError("Partial test")
        seed,size = int(record["seed"]),int(record["taxa"])
        i = replica.SEEDS[size].index(seed)
        folder,_ = bound("R367b", f"x{size}p{i}")
        row = {**record, **targets[record["case"],"all"], "subset":targets[record["case"],"burst"]["d_precision"]}
        calls.append(events.audit(row,folder))
    if len(calls)!=24:
        raise ValueError("Missing history")
    table(dest/"audit.tsv",calls)
    with patch.object(events.sim,"SEEDS",replica.SEEDS):
        table(dest/"sensitivity.tsv",list(events.contrast(calls)))
    return dict(validation=receipt,rule=digest(events.__file__))


def partition(old, new, direct, ref, species):
    if not old <= new:
        raise ValueError("Not a coarsening")
    parent_counts = defaultdict(Counter)
    for a,b in new-old:
        if (a,b) in direct:
            if species[a]==species[b]:
                raise ValueError("Direct call within species")
            tag = "direct"
        else:
            tag = "indirect_same" if species[a]==species[b] else "indirect_cross"
        parent_counts[tag]["tp" if ref[a]==ref[b] else "fp"] += 1
    return dict(parent_counts)


def yeast_errors(dest):
    prior,receipt = bound("R385","ygob")
    _,base = bound("R158","ygob")
    record = yeast.inputs(yeast.ROOT)
    if record["dataset"]!="ygob" or record["mode"]!="phy":
        raise ValueError("Wrong yeast panel")
    cp = yeast.ROOT/"out"/WORKING/"high_sensitivity_checkpoint"
    names = (cp/"gene_names.txt").read_text().splitlines()
    ids = {g:i for i,g in enumerate(names)}
    sp = np.load(cp/"gene_to_species.npy")
    species = dict(zip(names,sp,strict=True))
    _,_,_,_,pillars,universe = yeast.yc.ygob.preflight(ARCHIVE)
    known = yeast.yc.membership(pillars)
    if set(names)!=universe or len(names)!=len(universe):
        raise ValueError("Mismatched input")
    og = yeast.yc.groups(frozen("ygob","phy"),"phy")
    with np.load(prior/"calls.npz") as data:
        recovered = yeast.groups(names,data["original"])
        challenger = yeast.groups(names,data["final"])
        keys = data["native"]
        extra = data["extra"]
    def calls(root):
        return native_pairs(root/"out"/PHY/"orthohmm_pairwise_orthologs.tsv",ids,sp)
    if (not np.array_equal(calls(yeast.ROOT),keys) or
        set(map(frozenset,recovered.values()))!=set(map(frozenset,yeast.yc.groups(yeast.ROOT,"phy").values()))):
        raise ValueError("Different recovery projections")
    accepted = np.setdiff1d(keys,calls(frozen("ygob","phy")),assume_unique=True)
    truth = yeast.yc.projected(pillars,universe)
    accounting,summary = [],[]
    for arm,prior_groups,groups,new_pairs in (("recovery",og,recovered,accepted),
                                             ("challenger",recovered,challenger,extra)):
        old,new = [yeast.yc.projected(x,known) for x in (prior_groups,groups)]
        direct = {tuple(sorted((names[i],names[j]))) for i,j in zip(*np.divmod(new_pairs,len(names)))}
        stats = partition(old,new,direct,known,species)
        delta = yeast.yc.change(truth,old,new)
        if any(sum(a[k] for a in stats.values())!=delta["added_"+k] for k in ("tp","fp")):
            raise ValueError("Different change")
        if arm=="challenger":
            row, = (r for r in rows(prior/"scores.tsv") if r["experiment"]==arm)
            if any(int(row[k])!=delta[k] for k in ("added_tp","added_fp")):
                raise ValueError("Scores changed")
        elif any(int(row["tp"])!=len(pred&truth) or int(float(row["fp"]))!=len(pred-truth)
                 for row in rows(HERE/"R158_scores.tsv") if row["mode"]=="phy"
                 for pred in [old if row["arm"]=="control" else new]):
            raise ValueError("R158 different")
        parents = yeast.yc.membership(groups)
        totals = defaultdict(Counter)
        for a,b in new-old:
            if parents[a]!=parents[b]:
                raise ValueError("Not in common group")
            kind = "direct" if (a,b) in direct else "indirect"
            totals[kind,parents[a]]["tp" if known[a]==known[b] else "fp"]+=1
        for r in concentration(totals):
            if r["channel"]!="all":
                summary.append(dict(arm=arm,**r))
        grouped = defaultdict(Counter)
        for (_,parent),values in totals.items():
            grouped["combined",parent].update(values)
        summary.append(dict(arm=arm,**next(concentration(grouped))))
        for tag in ("direct","indirect_cross","indirect_same"):
            row = stats.get(tag,Counter())
            a,b = row["tp"],row["fp"]
            accounting.append(dict(arm=arm,kind=tag,tp=a,fp=b,total=a+b,
                 marginal_precision=a/(a+b) if a+b else None,universe=len(names),pillars=len(pillars)))
    table(dest/"projection.tsv",accounting)
    table(dest/"concentration.tsv",summary)
    return dict(validation=receipt,recovery=base)


def run(dest, cohort):
    dest.mkdir()
    clock = {}
    with timed(clock,cohort):
        result = {"replica":histories,"ygob":yeast_errors}[cohort](dest)
    write(dest/"verified.json",dict(dataset=cohort,job=os.environ["SLURM_JOB_ID"],clock=clock,
          code=digest(__file__),parents=result,files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1],sys.argv[2])
