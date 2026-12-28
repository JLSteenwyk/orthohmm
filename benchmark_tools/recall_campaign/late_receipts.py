"""R982. Link later research receipts to versioned drivers, not imports."""
from collections import Counter, defaultdict
import os
import shutil
import sys

from allocation_audit import bindings
from common import HERE, REC, digest, read, task_cpus, write
from nested_receipts import children, labels
from panel import rows
from report import table
from source_receipts import CUTOFF, invocation


def earlier(name, fields):
    values = {}
    for study in ("R681b","R981"):
        data = [tuple(r[f] for f in fields.split()) for r in rows(HERE/f"{study}_{name}.tsv")]
        if not data or len(data)!=len(set(data)):
            raise ValueError(("Duplicate identity",study,name))
        values[study] = set(data)
    if not values["R681b"]<=values["R981"]:
        raise ValueError(("Lost historical rows",name))
    return dict(table=name,earlier=len(values["R681b"]),later=len(values["R981"]))


def inventory():
    return [earlier(name,fields) for name,fields in [
        ("registry","id script first_record entry_with_script entry_blob"),
        ("scripts","file revision blob sha256"),("assets","asset initial")]]


def attribute(driver,observations,versions):
    if not driver:
        return dict(match="no_command")
    matches = defaultdict(set)
    for field,value in observations:
        if value in versions.get(driver,{}):
            matches[value].add(field)
    if not matches:
        return dict(match="no_digest" if driver in versions else "no_version")
    if len(matches)!=1:
        raise ValueError(("Conflicting driver digests",driver))
    value, = matches
    paths = sorted(matches[value])
    direct = any(field.startswith("root.") and field.count(".")==1 for field in paths)
    return dict(match="direct" if direct else "nested",recorded=value,fields=",".join(paths),
                revisions=",".join(sorted(versions[driver][value])))


def collect(last):
    logs = bindings(last)
    versions = defaultdict(lambda:defaultdict(set))
    for r in rows(HERE/"R981_scripts.tsv"):
        versions[r["file"]][r["sha256"]].add(r["revision"])
    out = []
    for receipt in sorted((REC/"results").glob("R*/verified.json")):
        doc = read(receipt)
        job = int(doc["job"])
        if not CUTOFF<job<=last:
            continue
        log = logs[job]
        driver = invocation(log.read_text(errors="replace"))
        observed = (children(receipt.parent,doc) if isinstance(doc.get("files",{}),dict)
                    else labels(doc,"root"))
        out.append(dict(run=receipt.parent.name,job=job,receipt=digest(receipt),
                        log_sha256=digest(log),driver=driver,**attribute(driver,observed,versions)))
    if not out or len({r["job"] for r in out})!=len(out):
        raise ValueError("Missing inventory or duplicate job")
    return sorted(out,key=lambda r:r["job"])


def reconcile():
    stamps = {int(r["job"]):r["log_sha256"] for r in rows(HERE/"R917_extension.tsv")}
    status = Counter()
    jobs = set()
    for r in rows(HERE/"R982_drivers.tsv"):
        job = int(r["job"])
        if job<=CUTOFF or job in jobs or stamps.get(job)!=r["log_sha256"]:
            raise ValueError(("Missing or inconsistent command",job))
        jobs.add(job)
        status[r["match"]]+=1
    if not jobs:
        raise ValueError("No driver receipts")
    return status


def run(label,last):
    if task_cpus()!=1 or shutil.disk_usage(REC).free<200*2**30:
        raise ValueError("Resource budget")
    last = int(last)
    if not CUTOFF<last<int(os.environ["SLURM_JOB_ID"]):
        raise ValueError("Invalid final job")
    tables = dict(history=inventory(),drivers=collect(last))
    out = REC/"results"/label
    out.mkdir()
    for k,v in tables.items():
        table(out/(k+".tsv"),v)
    write(out/"verified.json",dict(dataset="all",job=os.environ["SLURM_JOB_ID"],
          script=digest(__file__),after=CUTOFF,through=last,
          inputs={s+"_"+n:digest(HERE/(s+"_"+n+".tsv")) for s in ("R681b","R981")
                  for n in ("scripts","registry","assets")},
          files={k+".tsv":digest(out/(k+".tsv")) for k in tables}))


if __name__=="__main__":
    run(*sys.argv[1:])
