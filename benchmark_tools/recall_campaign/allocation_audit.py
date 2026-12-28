"""Reconcile campaign attempt logs to Slurm. Not performance measurements."""
import argparse
from collections import Counter
import re
import subprocess

from common import HERE,REC,digest,read
from panel import rows
from report import table

# Known attempts without named REC logs: probes and unlaunched dependencies.
EXTRA = {107050,107357,107358,107436,107517,107753,108858,108859,108943,
         109031,109032,*range(109034,109042)}
FIRST = 106653
REGISTRY = 109450
# R541C was running at the initial audit. Keep that snapshot immutable.
DEFERRED = {109282}
# Post-snapshot withdrawals do not appear in the log directory.
WITHDRAWN = {111337: ("r922qfo", "R922a"), 111566: ("r962ob4", "R962a")}
FIELDS = ("JobIDRaw","JobName","WorkDir","State","ExitCode","ElapsedRaw","ReqCPUS","ReqMem","Start")
# Four regeneration jobs ran inside their extracted, isolated packets.
EXTRACTS = {110170: "R715a", 110171: "R715a", 110240: "R722", 110241: "R722"}


def expected_dir(job):
    if job not in EXTRACTS:
        return REC
    return REC/f"results/{EXTRACTS[job]}-local/payload/benchmark_tools/recall_campaign"


def bindings(last):
    files = {}
    for f in (REC/"logs").glob("r*-*.log"):
        tag = re.fullmatch(r"(r\d+\w*)-(\d+)\.log",f.name)
        if not tag:
            raise ValueError(("Unexpected log",f.name))
        job = int(tag[2])
        if FIRST<=job<=last:
            if job in files:
                raise ValueError(("Multiple logs",job))
            files[job] = f
    return files


def scheduled(ids):
    for start in range(0,len(ids),160):
        jobs = ids[start:start+160]
        out = subprocess.check_output(["sacct","-n","-P","-X","-j",",".join(map(str,jobs)),
                                       "-o",",".join(FIELDS)],text=True)
        pending = set(jobs)
        for line in out.splitlines():
            r = dict(zip(FIELDS,line.split("|"),strict=True))
            job = int(r["JobIDRaw"])
            if (job not in pending or r["WorkDir"]!=str(expected_dir(job)) or
                    not re.fullmatch(r"oh-r\d+\w*",r["JobName"])):
                raise ValueError(("Unexpected scheduler result",job))
            pending.remove(job)
            yield job,r
        if pending:
            raise ValueError(("No scheduler metadata",sorted(pending)))


def record(job,row,log,prior):
    name = row["JobName"][3:]
    state = row["State"].split()[0]
    tag = row["ExitCode"]
    launched = row["Start"] not in ("None","Unknown","")
    if (state not in ("COMPLETED","CANCELLED","FAILED","TIMEOUT") or
            state=="COMPLETED" and (tag!="0:0" or not launched)):
        raise ValueError(("Nonfinal or inconsistent allocation",job))
    if log is None:
        unstarted = (job in WITHDRAWN and name==WITHDRAWN[job][0] and not launched and
                     state=="CANCELLED" and tag=="0:0" and int(row["ElapsedRaw"])==0)
        if not (job in EXTRA or unstarted) or state=="COMPLETED" or prior:
            raise ValueError(("Unexplained missing log",job))
    elif log.name!=f"{name}-{job}.log":
        raise ValueError(("Mismatched log",job))
    sha = digest(log) if log else None
    if prior is not None:
        if (sha!=prior["log_sha256"] or tag!=str(prior["exit"])+":0" or
                (state=="COMPLETED")!=(int(prior["exit"])==0)):
            raise ValueError(("R647 conflict",job))
    return dict(job=job,task=name,state=state,exit_signal=tag,started=launched,
        requested_cpus=int(row["ReqCPUS"]),requested_ram=row["ReqMem"],
        allocation_s=int(row["ElapsedRaw"]),R647_runs=prior["runs"] if prior else None,
        log_sha256=sha)


def reconcile(last):
    logs = bindings(last)
    old = {int(r["job"]):r for r in rows(HERE/"R647_status.tsv")}
    ids = sorted((logs.keys()|EXTRA)-(DEFERRED if last==REGISTRY else set()))
    if last<REGISTRY or not set(old)<=set(ids):
        raise ValueError("Historical audit missing")
    found = [record(i,r,logs.get(i),old.get(i)) for i,r in scheduled(ids)]
    if len(found)!=len(ids):
        raise ValueError("Missing attempts")
    return sorted(found,key=lambda r:r["job"])


def earlier():
    from tree_qa import resources

    evidence = []
    for r in rows(HERE/"R070_jobs.tsv"):
        folder = REC/"results"/("R070-"+r["dataset"])
        p = folder/"verified.json"
        doc = read(p)
        if (digest(p)!=r["sha256"] or doc["job"]!=r["job"] or doc["dataset"]!=r["dataset"] or
                doc["code"]!=digest(HERE/"check_evidence.py") or
                doc["app"]!=digest(REC/"trial03/orthohmm/recovery_evidence.py")):
            raise ValueError("Changed sparse evidence")
        for arm,c in doc["evidence"].items():
            evidence.append(dict(dataset=r["dataset"],mode=arm,job=r["job"],
                                 input_hits=doc["hits"],leaders=doc["rows"],extra=doc["supplement"],**c))
    if len(evidence)!=6:
        raise ValueError("Incomplete trials")
    table(HERE/"R070_evidence.tsv",evidence)
    p = REC/"logs/r535qfo-109016.log"
    resource = resources(p.read_text())
    if resource["status"]!=1:
        raise ValueError("Unexpected first R535 attempt")
    table(HERE/"R535_jobs.tsv",[dict(run="R535",dataset="qfo",job=109016,**resource,sha256=digest(p))])


def run(label="R655",last=REGISTRY):
    if (label=="R655")!=(last==REGISTRY):
        raise ValueError("Use a new label for later audits")
    data = reconcile(last)
    if label=="R655":
        earlier()
    elif any(r["log_sha256"]!=digest(REC/f"logs/{r['task']}-{r['job']}.log")
             for r in rows(HERE/"R655_attempts.tsv") if r["log_sha256"]!="NA"):
        raise ValueError("Earlier log changed")
    table(HERE/f"{label}_attempts.tsv",data)
    print(len(data),Counter(r["state"] for r in data),
          "not started",sum(not r["started"] for r in data))


if __name__=="__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--label",default="R655")
    p.add_argument("--last",type=int,default=REGISTRY)
    args = p.parse_args()
    run(args.label,args.last)
