"""R656. Tie selected empirical source files to completed campaign tasks."""
import hashlib
import os
from pathlib import Path
import sys

import numpy as np

from common import HERE,REC,SPEED,PHY,digest,frozen,read,write
from endpoint_tables import keyed
from panel import rows
from report import table

# Excludes pre-campaign tasks (including historical comparators). R178b
# validates their readback, but is not itself the prior timing panel.
RESULTS = ("R135 R136 R156 R157 R158 R159 R160 R161 R162 R164 R175 R176 R178b "
           "R179 R180 R273b R330 R466 R487 R492 R506 R510 R511 R530 R537 R538 "
           "R560b R562 R634 R639 R642 R644c").split()
TRACE = {"R002":("pairs.npy","pair_keys_sha"),"R003":("trace.npz","trace"),
         "R004":("layers.npz","sha")}


def allocation(attempts,job):
    r = attempts[job]
    if (r["state"]!="COMPLETED" or r["exit_signal"]!="0:0" or
            r["started"]!="True" or r["log_sha256"]=="NA"):
        raise ValueError(("Ineligible source",job))
    log = REC/"logs"/(r["task"]+"-"+job+".log")
    if digest(log)!=r["log_sha256"]:
        raise ValueError("Execution log has changed")
    return r


def eligible_files(path,record,extra):
    files = dict(record.get("files",{}))
    if extra:
        filename,tag = extra
        files[filename] = record[tag]
    for filename,sha in sorted(files.items()):
        if Path(filename).is_absolute() or ".." in Path(filename).parts:
            raise ValueError("Expected relative receipt entry")
        target = path.parent/filename
        if digest(target)!=sha:
            raise ValueError(("Changed receipt entry",path.parent.name,filename))
        yield target


def material(attempts,category,path,job,sha,extra=None):
    row = allocation(attempts,job)
    if digest(path)!=sha:
        raise ValueError(("Changed receipt",category,job))
    if path.suffix==".json":
        obj = read(path)
        if str(obj["job"])!=job:
            raise ValueError(("Mismatched execution",category,job))
        files = list(eligible_files(path,obj,extra))
    else:
        if sha!=row["log_sha256"]:
            raise ValueError("Unlinked test")
        files = []
    return dict(category=category,job=job,task=row["task"],receipt=path.relative_to(REC).as_posix(),
                sha256=sha,files_verified=len(files),bytes_verified=sum(p.stat().st_size for p in files))


def check_qfo(ep,metric,file):
    if (ep["pair_sha"]!=metric["pair_sha"] or int(ep["total"])!=int(metric["submitted"]) or
            ep["total"]!=ep["retained"] or metric["sha256"]!=file["sha256"] or
            any(float(file[k])!=float(metric[k]) for k in ("precision","recall","f1"))):
        raise ValueError("QfO assessment mismatch")


def archived_control(metrics):
    assessment = SPEED/"qcan23-98155/assessment.json"
    meta = read(SPEED/"qcanread23-98170.json")
    official = read(assessment)
    run = read(REC/"results/R002-qfo/verified.json")
    keys = np.load(REC/"results/R002-qfo/pairs.npy",allow_pickle=False)
    native = digest(frozen("qfo","phy")/"out"/PHY/"orthohmm_pairwise_orthologs.tsv")
    if (native!=run["native_sha"] or native!=meta["inference"]["native"] or
        digest(assessment)!=meta["assessment"] or official["scores"]["conversion"]["removed_mapping_pairs"]
        or len(keys)!=meta["inference"]["pairs"]):
        raise ValueError("Frozen native control changed")
    ep = dict(total=official["audit"]["submitted"],retained=len(keys),pair_sha=hashlib.sha256(keys).hexdigest())
    for e in ("VGNC","SwissTrees","TreeFam-A"):
        r = metrics["phy","control",e]
        if r["assessment"]!=meta["assessment"]:
            raise ValueError("Unlinked historical assessment")
        check_qfo(ep,r,official["endpoints"][e+" F"])


def qfo():
    metrics = keyed(rows(HERE/"R175_scores.tsv"),"mode","arm","endpoint")
    identity = keyed(rows(HERE/"R175_identity.tsv"),"mode")
    actual = keyed((r for r in rows(HERE/"R492_audit.tsv") if r["dataset"]=="qfo"),
                   "arm","mode","endpoint")
    for k,r in metrics.items():
        arm = "recovery" if r["arm"]=="candidate" else "control"
        b = actual.pop((arm,r["mode"],r["endpoint"]))
        if (r["submitted"]!=b["predicted_cross_species_pairs"] or
             any(float(b[x])!=float(r[x]) for x in ("precision","recall","f1"))):
            raise ValueError(("QfO score differs from CLI readback",k))
    if len(metrics)!=12 or actual:
        raise ValueError("Incomplete official crosswalk")
    archived_control(metrics)
    for label,job,mode,arm in (("R153","107291","seq","control"),
             ("R154","107298","seq","candidate"),("R155","107299","phy","candidate")):
        root = REC/"official"/label
        receipt = root/"verified.json"
        obj = read(receipt)
        ep = read(root/"inputs.json")
        scores = read(root/"native.json")["endpoints"]
        if (obj["code"]!=digest(HERE/"official_recall.py") or
                (ep["mode"],ep["arm"])!=(mode,arm) or
                obj["files"]["pairs.tsv"]!=obj["files"]["pairs.qfo.tsv"]):
            raise ValueError("Conversion or script changed")
        stamp = digest(receipt)
        if arm=="candidate":
            link = identity[mode,]
            audit = "R159" if mode=="seq" else "R160"
            if (digest(REC/f"results/R175-{mode}/scores.tsv")!=link["scoring_sha256"] or
                 digest(REC/f"results/{audit}-qfo/audit.json")!=link["audit_sha256"] or
                 ep["pair_sha"]!=link["pair_sha"]):
                raise ValueError("Unlinked QfO submission")
        for e in ("VGNC","SwissTrees","TreeFam-A"):
            if metrics[mode,arm,e]["assessment"]!=stamp:
                raise ValueError("Unlinked native score receipt")
            check_qfo(ep,metrics[mode,arm,e],scores[e+" F"])
        yield "official",receipt,job,stamp


def sources():
    for r in rows(HERE/"TRACE_inventory.tsv"):
        root = REC/"results"/(r["experiment"]+"-"+r["dataset"])
        yield "trace",root/r["receipt"],r["job"],r["sha256"],TRACE.get(r["experiment"])
    for run in RESULTS:
        for r in rows(HERE/(run+"_jobs.tsv")):
            root = REC/"results"/(r["run"]+"-"+(r["block"] if run=="R179" else r["dataset"]))
            yield "analysis",root/"verified.json",r["job"],r["sha256"]
    for r in rows(HERE/"R222_ledger.tsv"):
        root = REC/("production" if r["experiment"]=="R139" else "confirmation")
        yield ("recovery",root/f"{r['experiment']}-{r['dataset']}-{r['mode']}"/"verified.json",
               r["job"],r["execution"])
    for r in rows(HERE/"R179_records.tsv"):
        yield "timing",REC/"production"/r["run"]/"verified.json",r["job"],r["receipt"]
    for r in rows(HERE/"confirmation_generation.tsv"):
        yield "generation",REC/"simulation"/r["phase"]/"verified.json",r["job"],r["sha256"]
    for source in ("R137_jobs","R149_jobs","R150_jobs","R151_jobs","R152_jobs","R510_sources"):
        for r in rows(HERE/(source+".tsv")):
            yield "transfer",REC/"results"/r["run"]/"verified.json",r["job"],r["sha256"]
    for r in rows(HERE/"R539_jobs.tsv"):
        yield "tests",REC/"logs"/f"r539{r['dataset']}-{r['job']}.log",r["job"],r["sha256"]
    yield from qfo()


def run(dest):
    dest.mkdir()
    attempts = {r["job"]:r for r in rows(HERE/"R655_attempts.tsv")}
    plan = list(sources())
    records = [material(attempts,*item) for item in plan]
    observed = {r["job"] for r in records}
    if (len(records)!=len(observed) or
        any(r["audit_job"] not in observed for r in rows(HERE/"R222_ledger.tsv")) or
        sum(r["category"]=="recovery" for r in records)!=8 or
        sum(r["category"]=="timing" for r in records)!=36):
        raise ValueError("Duplicate or missing binding")
    table(dest/"receipts.tsv",records)
    write(dest/"verified.json",dict(job=os.environ["SLURM_JOB_ID"],dataset="all",
          script=digest(__file__),attempts=digest(HERE/"R655_attempts.tsv"),
          files={"receipts.tsv":digest(dest/"receipts.tsv")}))
    print("receipts",len(records),"verified",sum(r["files_verified"] for r in records),"nested files")


if __name__=="__main__":
    run(REC/"results"/sys.argv[1])
