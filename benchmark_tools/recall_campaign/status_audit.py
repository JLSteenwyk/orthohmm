"""Verify command statuses of jobs actually represented in campaign tables."""
from collections import defaultdict
import argparse
import re

from common import REC,HERE,digest
from panel import rows
from report import table


def outcome(text):
    if "Command terminated by signal" in text:
        raise ValueError("Termination despite printed exit value")
    matches=re.findall(r"Exit status: (\d+)",text)
    if len(matches)!=1:
        raise ValueError("Missing or ambiguous status")
    return int(matches[0])


def collect(cutoff):
    statuses={r["id"]:r["decision"] for r in rows(HERE/"EXPERIMENTS.tsv")}
    ids=defaultdict(list)
    for path in sorted(HERE.glob("R*_jobs.tsv")):
        run=path.stem.split("_",1)[0]
        for r in rows(path):
            if not r.get("job","").isdigit() or int(r["job"])>cutoff:
                continue
            ids[int(r["job"])].append((run,r.get("exit",r.get("status"))))
    logs=defaultdict(list)
    for p in (REC/"logs").glob("*.log"):
        m=re.search(r"-(\d+)\.log$",p.name)
        if m and int(m[1]) in ids:
            logs[int(m[1])].append(p)
    for i,reports in sorted(ids.items()):
        if len(logs[i])!=1:
            raise ValueError(("Not one log",i))
        path=logs[i][0]
        status=outcome(path.read_text(errors="replace"))
        for run,record in reports:
            if status and (record!=str(status) or not statuses[run].startswith("failed")):
                raise ValueError(("Undeclared failure",i,run))
            if not status and record is not None and record.isdigit() and int(record):
                raise ValueError(("Conflicting record",i,run))
        yield dict(job=i,runs=",".join(sorted(set(run for run,_ in reports))),
                   exit=status,assessment="recorded failure" if status else "command completed",
                   log_sha256=digest(path))


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("label")
    parser.add_argument("last",type=int)
    a=parser.parse_args()
    table(HERE/(a.label+"_status.tsv"),list(collect(a.last)))
