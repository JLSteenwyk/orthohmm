"""R693. Record exact reruns without retroactively claiming script identity."""
from collections import Counter
import json
import os
import sys
from hashlib import sha256

from common import HERE,REC,digest,read,write
from endpoint_tables import keyed
from panel import rows
from report import table
from screen_report import cost
from source_receipts import invocation
from version_replay import scientific,stamp


DATA = ("ob","three","qfo")
REPLAY = {"R002":"R688","R022":"R689","R203":"R690","R366":"R691","R420":"R692"}


def cost_table():
    # R002-derived receipts predate the dataset field.
    records = []
    for d in DATA:
        path = REC/f"results/R688-{d}/verified.json"
        prior = read(path)
        if set(prior["arms"])!={"seq","phy","candidate"}:
            raise ValueError("Missing arm")
        records.append(dict(run="R688",dataset=d,**cost(path)))
    table(HERE/"R688_jobs.tsv",records)


def clean(meta):
    return {k:v for k,v in meta.items() if k not in ("times","job")}


def products(root,before,second,after,tag):
    if tag=="R002":
        if clean(before)!=clean(after) or any(
                digest(p/"pairs.npy")!=after["pair_keys_sha"] for p in (root,second)):
            raise ValueError("Baseline scores, counts, references or pairs differ")
        yield "verified.json",sum(len(v["endpoints"]) for v in before["arms"].values()),None,\
              sha256(json.dumps(clean(after),sort_keys=True).encode()).hexdigest()
        yield "pairs.npy",None,None,after["pair_keys_sha"]
        return
    if not before["files"] or before["files"].keys()!=after["files"].keys():
        raise ValueError("Missing products")
    for k,h in before["files"].items():
        if digest(root/k)!=h:
            raise ValueError("Original product differs")
        if k.endswith(".tsv"):
            data = scientific(root/k)
            if data!=scientific(second/k):
                raise ValueError(("Scores changed in replay",root.name,k))
            yield k,len(data)-1,len(data[0]),sha256(json.dumps(data).encode()).hexdigest()
        else:
            if after["files"][k]!=h:
                raise ValueError(("Different saved evidence",root.name,k))
            yield k,None,None,h


def verify(r,path,trace):
    tag = r["id"]
    current = REPLAY[tag]
    ds = r["run"].split("-")[1]
    old = REC/"results"/r["run"]
    if digest(old/"verified.json")!=path["receipt"]:
        raise ValueError("Earlier receipt changed")
    before = read(old/"verified.json")
    if tag=="R002" and trace[ds,]["sha256"]!=path["receipt"]:
        raise ValueError("Wrong canonical receipt")
    if tag=="R002":
        base = REC/f"results/{current}-{ds}"
        after = read(base/"verified.json")
        row, = [x for x in rows(HERE/"R688_jobs.tsv") if x["dataset"]==ds]
        if digest(base/"verified.json")!=row["sha256"]:
            raise ValueError("Different R688 metadata")
    else:
        base,after = stamp(current,ds)
    log, = (REC/"logs").glob(f"*-{after['job']}.log")
    name = invocation(log.read_text())
    if name!=r["driver"]:
        raise ValueError("Not the intended replay")
    for product,n,p,h in products(old,before,base,after,tag):
        yield dict(study=ds,original=tag,rerun=current,old_job=r["job"],job_number=after["job"],
                   product=product,rows=n,columns=p,sha256=h,invocation=name,checked_code=digest(HERE/name))


def run(label):
    trace = keyed((r for r in rows(HERE/"TRACE_inventory.tsv") if r["experiment"]=="R002"),"dataset")
    catalog = keyed(rows(HERE/"R682_drivers.tsv"),"run")
    attached = keyed(rows(HERE/"R687_bindings.tsv"),"run")
    tests,coverage = [],Counter()
    for run,item in catalog.items():
        if item["classification"]=="exact":
            coverage["recorded in receipt"]+=1
    for r in rows(HERE/"R686_child.tsv"):
        name = r["run"]
        if r["assignment"]=="nested":
            coverage["recorded in nested metadata"]+=1
        elif r["id"] in REPLAY:
            tests.extend(verify(r,catalog[name,],trace))
            coverage["reproduced scientific products"]+=1
        elif (name,) in attached:
            coverage[attached.pop((name,))["source"]]+=1
        elif r["assignment"].startswith("reproduced_as_"):
            coverage["reproduced scientific products"]+=1
        elif name=="R184-three":
            stamps = []
            for key in ("R184-three","R184b-three"):
                f = REC/"results"/key
                if (digest(f/"verified.json")!=catalog[key,]["receipt"] or
                        read(f/"verified.json")["files"]["space.tsv"]!=digest(f/"space.tsv")):
                    raise ValueError("Space drift")
                stamps.append(digest(f/"space.tsv"))
            if stamps[0]!=stamps[1] or catalog["R184b-three",]["classification"]!="exact":
                raise ValueError("Unconfirmed secondary result")
            coverage["reproduced scientific products"]+=1
        elif name=="R195-qfo" or r["assignment"]=="failed_not_used":
            coverage["failed or superseded; not used"]+=1
        else:
            raise ValueError(("Unhandled source gap",name))
    if attached or sum(coverage.values())!=len(catalog) or len({r["job_number"] for r in tests})!=15:
        raise ValueError("Coverage incomplete")
    dest = REC/"results"/label
    dest.mkdir()
    table(dest/"replays.tsv",tests)
    table(dest/"summary.tsv",[dict(basis=k,receipts=n) for k,n in sorted(coverage.items())])
    write(dest/"verified.json",dict(dataset="all",job=os.environ["SLURM_JOB_ID"],script=digest(__file__),
          files={k:digest(dest/k) for k in ("replays.tsv","summary.tsv")}))


if __name__=="__main__":
    if sys.argv[1]=="cost":
        cost_table()
    else:
        run(sys.argv[1])
