"""R258. Locked W0 and WT tests. No alternative assignments on the stress histories."""
import os
import sys
import numpy as np

from copy_challenge import SHARDS,verified,ROOT
from copy_method import trial
from common import HERE,REC,WORKING,digest,read,write,timed,task_cpus
from flow_witness import witnesses
from reference import contains
from separate_calls import masks
from stress_cli import validate
from stress_report import paired,CONDITIONS
from panel import rows
from report import table

LOCKED = ("W0","WT")


def lock():
    src = HERE/"R257_gate.tsv"
    if tuple(sorted(r["experiment"] for r in rows(src) if r["advance"]=="True"))!=LOCKED:
        raise ValueError("Changed choices")
    meta = read(REC/"results/R257-dev/verified.json")
    if meta["issue"]!=digest(HERE/"separate_calls.py"):
        raise ValueError("Changed WT decision")
    return digest(src)


def select(g,sp,h,w,wp):
    subset = wp[~contains(w,wp)]
    if not contains(wp,w).all() or np.any(np.diff(wp)<=0):
        raise ValueError("Missing W calls")
    if not len(subset):
        return w
    votes = witnesses(sp,g,h,subset)
    keep = masks(votes)["WT"]
    if not np.array_equal(keep,(votes[:,0]==2)&(votes[:,3]>=1)&(votes[:,6]==0)):
        raise ValueError("Incorrect triangle")
    return np.sort(np.r_[w,subset[keep]])


def replay(root,z):
    cp = root/"out"/WORKING/"high_sensitivity_checkpoint"
    names,sp,*hits = trial.load_accuracy_checkpoint(cp)
    sp = np.asarray(sp,np.int32)
    ids = {g:i for i,g in enumerate(names)}
    if list(names)!=z["names"].tolist() or len(ids)!=len(names):
        raise ValueError("Mismatched genes")
    w,wp = z["W_pairs"],z["WP_pairs"]
    h = None
    if len(wp)>len(w):
        store = trial.SequenceStore.from_fasta_directory(root/"input",sorted(p.name for p in (root/"input").iterdir()))
        lengths = np.zeros(len(names),np.int32)
        for _,k,n in store.get_gene_lengths():
            lengths[ids[k]] = n
        if not np.all(lengths):
            raise ValueError("Unmapped lengths")
        genes,mask = trial.rec.representatives(z["sequence"],sp,lengths)
        extra,count = trial.mt.search(store,ids,sp,genes,mask,"BLOSUM62",1e-4,task_cpus())
        metrics = read(root/"metrics.json")["counts"]
        if metrics["recovery_candidates"]!=count or metrics["recovery_significant_hits"]!=len(extra[0]):
            raise ValueError("Different search")
        h = trial.rec.evidence.leaders(sp,hits,extra)
    return ids,{"W0":w,"WT":select(z["original"],sp,h,w,wp)}


def one(root,record,result):
    src = root/"copy_projection.npz"
    if digest(src)!=result["WP"]["projection"] or digest(record["truth"])!=record["truth_sha256"]:
        raise ValueError("Unrecognized simulation")
    with np.load(src) as z:
        ids,options = replay(root,z)
        prior = z["native"]
        new = z["WP"]
    n = len(ids)
    truth = read(record["truth"])
    expected = {min(ids[a],ids[b])*n+max(ids[a],ids[b]) for a,b in truth["ortholog_pairs"]}
    if len(expected)!=truth["ortholog_pair_count"]:
        raise ValueError("Invalid truth")
    target = np.array(sorted(expected),np.int64)
    old = trial.summary(prior,target)
    out = []
    for label in LOCKED:
        keys = options[label]
        a,b = np.divmod(keys,n)
        if (contains(prior,keys).any() or np.any(np.diff(keys)<=0) or np.any(new[a]!=new[b])):
            raise ValueError("Wrong added calls")
        delta = trial.summary(np.sort(np.r_[prior,keys]),target)
        r = result["WP"]
        true = sum(int(k) in expected for k in keys)
        if (delta["tp"]-old["tp"]!=true or delta["fp"]-old["fp"]!=len(keys)-true
                or any(old[k]!=float(r["control_"+k]) for k in old)
                or label=="W0" and any(delta[k]!=float(result["W"][k]) for k in delta)):
            raise ValueError("Prior prediction failed independent verification")
        out.append(dict(seed=record["seed"],condition=record["condition"],experiment=label,
                joins=int(r["joins"]),shattered=int(r["shattered"]),added=len(keys),
                profile_calls=len(keys)-len(options["W0"]),**delta,
                **{"d_"+k:delta[k]-old[k] for k in old}))
    return out


def run(dest,sha):
    validate()
    gate = lock()
    data = verified(sha)
    truth = {(str(r["seed"]),r["condition"]):r for r in data}
    attempts = list(rows(HERE/"R253_attempts.tsv"))
    successful = [r for r in attempts if r["status"]=="complete"]
    if len(attempts)!=len(truth) or not successful:
        raise ValueError("No complete set of attempts")
    receipts = {r["dataset"]:r for r in rows(HERE/"R253_jobs.tsv")}
    dest.mkdir()
    clock = {}
    scores = []
    for i in range(SHARDS):
        base = REC/f"results/R253-p{i}"
        receipt = base/"verified.json"
        summary = read(receipt)
        stamp = receipts[f"p{i}"]
        if digest(receipt)!=stamp["sha256"] or stamp["target"]!=sha:
            raise ValueError("Wrong controls")
        outcomes = {}
        if "scores.tsv" in summary["files"]:
            if digest(base/"scores.tsv")!=summary["files"]["scores.tsv"]:
                raise ValueError("Changed comparator")
            for r in rows(base/"scores.tsv"):
                if r["endpoint"]=="native":
                    outcomes.setdefault((r["seed"],r["condition"]),{})[r["experiment"]] = r
        for attempt in rows(base/"attempts.tsv"):
            key = attempt["seed"],attempt["condition"]
            record = truth.pop(key)
            if attempt["status"]=="complete":
                with timed(clock,attempt["case"]):
                    scores.extend(one(base/attempt["case"],record,outcomes.pop(key)))
        if outcomes:
            raise ValueError("Unused controls")
    if truth or len(scores)!=2*len(successful):
        raise ValueError("Missing cases")
    entries = []
    for label in LOCKED:
        for cond in (*CONDITIONS,"both"):
            data = [r for r in scores if r["experiment"]==label and (cond=="both" or cond==r["condition"])]
            entries.extend(paired(label,cond,data))
    table(dest/"scores.tsv",scores)
    table(dest/"clusters.tsv",entries)
    validate()
    write(dest/"verified.json",dict(dataset="stress",job=os.environ["SLURM_JOB_ID"],code=digest(__file__),
          clock=clock,sha=sha,gate=gate,assignments=digest(HERE/"R253_jobs.tsv"),
          files={f.name:digest(f) for f in dest.iterdir()}))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1],sys.argv[2])
