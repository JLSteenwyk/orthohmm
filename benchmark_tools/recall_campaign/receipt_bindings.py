"""R687. Distinguish explicit binding, pilot metadata and recorded invocation."""
import os
import re
import sys

from allocation_audit import bindings
from common import HERE,REC,digest,read,write
from endpoint_tables import keyed
from panel import rows
from report import table
from source_receipts import CUTOFF


AUX = {
    "R033":("guard.json","guard"),
    "R100":("pilot.json","script"),
    "R233":("verification_build.json","driver"),
    "R349":("binding.json","method"),
}


def resolve(base,entry,receipt,logs,old):
    tag = entry["id"]
    if tag in AUX:
        filename,key = AUX[tag]
        path = base/filename
        extra = read(path)
        if tag=="R100":
            if set(extra)!={"script"}:
                raise ValueError("Changed pilot schema")
            status = "same_folder_only"
        else:
            if extra["receipt"]!=receipt or str(extra.get("job",entry["job"]))!=entry["job"]:
                raise ValueError("Mismatched binding")
            status = "explicit_binding"
        return status,extra[key],digest(path)
    if tag=="R538":
        job = entry["job"]
        f = logs[int(job)]
        h = digest(f)
        if old[job,]["log_sha256"]!=h:
            raise ValueError("Different source log")
        driver, = re.findall(r"^changes .* driver ([0-9a-f]{64})$",f.read_text(),re.M)
        return "job_log",driver,h
    raise ValueError("Unknown wrapper")


def run(label):
    logs = bindings(CUTOFF)
    old = keyed(rows(HERE/"R655_attempts.tsv"),"job")
    stamps = keyed(rows(HERE/"R682_drivers.tsv"),"run")
    versions = keyed(rows(HERE/"R681b_scripts.tsv"),"file","revision")
    data = []
    for r in rows(HERE/"R686_child.tsv"):
        if r["id"] not in AUX.keys()|{"R538"}:
            continue
        run = r["run"]
        base = REC/"results"/run
        receipt = stamps[run,]["receipt"]
        if digest(base/"verified.json")!=receipt:
            raise ValueError("Original receipt changed")
        kind,h,extra = resolve(base,r,receipt,logs,old)
        version, = (rev for (f,rev),v in versions.items() if f==r["driver"] and v["sha256"]==h)
        data.append(dict(run=run,id=r["id"],job=r["job"],source=kind,driver=r["driver"],
                         version=version,digest=h,binding=extra))
    if len(data)!=16:
        raise ValueError("Unexpected number of additional bindings")
    dest = REC/"results"/label
    dest.mkdir()
    table(dest/"bindings.tsv",data)
    write(dest/"verified.json",dict(dataset="all",job=os.environ["SLURM_JOB_ID"],script=digest(__file__),
        files={"bindings.tsv":digest(dest/"bindings.tsv")}))


if __name__=="__main__":
    run(sys.argv[1])
