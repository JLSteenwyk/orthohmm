"""R685. Verify replay by scientific outputs, not timing or script identity."""
import csv
from hashlib import sha256
import os
import sys

from common import HERE,REC,digest,read,write
from panel import rows
from report import table


PAIRS = [
    ("R043","R683",("ob","three"),"screen_sparse.py"),
    ("R113","R684",("ob","three","qfo"),"screen_risk.py"),
    ("R478","R478b",("qfo",),"nested_witness.py"),
    ("R560","R560b",("qfo",),"substrate_limits.py"),
]
COST = {"wall_s","cpu_s","process_hwm_kib"}


def scientific(path):
    with path.open() as f:
        table = csv.reader(f,delimiter="\t")
        fields = next(table)
        keep = [i for i,key in enumerate(fields) if key not in COST]
        if len(set(fields))!=len(fields) or not keep:
            raise ValueError("Invalid score table")
        data = [[fields[i] for i in keep]]
        for row in table:
            if len(row)!=len(fields):
                raise ValueError("Incomplete score row")
            data.append([row[i] for i in keep])
    if len(data)<2:
        raise ValueError("Empty score table")
    return data


def stamp(tag,ds):
    folder = REC/"results"/(tag+"-"+ds)
    meta = read(folder/"verified.json")
    job, = (r for r in rows(HERE/(tag+"_jobs.tsv")) if r["dataset"]==ds)
    if (digest(folder/"verified.json")!=job["sha256"] or job["job"]!=str(meta["job"]) or
            any(digest(folder/p)!=v for p,v in meta["files"].items())):
        raise ValueError("Unverified prior experiment")
    return folder,meta


def compare(tag,new,ds,driver):
    old,before = stamp(tag,ds)
    replay,after = stamp(new,ds)
    code = digest(HERE/driver)
    if (set(before["files"])!=set(after["files"]) or code not in after.values() or
            any(before.get(k)!=after.get(k) for k in ("policy",) if tag=="R113")):
        raise ValueError(("Missing products or different script",tag,ds))
    for name in sorted(before["files"]):
        n,columns,kind = None,None,"bytes"
        if name.endswith(".tsv"):
            data = scientific(old/name)
            if data!=scientific(replay/name):
                raise ValueError(("Unequal reported data",tag,ds,name))
            n,columns = len(data)-1,len(data[0])
            fingerprint = sha256("".join("\t".join(r)+"\n" for r in data).encode()).hexdigest()
            kind = "non-cost cells"
        elif before["files"][name]!=after["files"][name]:
            raise ValueError("Different evidence arrays")
        else:
            fingerprint = before["files"][name]
        yield dict(study=ds,prior=tag,replay=new,original_job=before["job"],replay_job=after["job"],
                   driver=driver,driver_sha256=code,product=name,comparison=kind,rows=n,columns=columns,
                   byte_match=before["files"][name]==after["files"][name],matched_sha256=fingerprint)


def run(label):
    data = [r for tag,new,studies,driver in PAIRS for ds in studies for r in compare(tag,new,ds,driver)]
    dest = REC/"results"/label
    dest.mkdir()
    table(dest/"replication.tsv",data)
    write(dest/"verified.json",dict(dataset="all",job=os.environ["SLURM_JOB_ID"],script=digest(__file__),
         files={"replication.tsv":digest(dest/"replication.tsv")}))


if __name__=="__main__":
    run(sys.argv[1])
