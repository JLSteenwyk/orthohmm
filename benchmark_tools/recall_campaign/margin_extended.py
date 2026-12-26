"""R568: exact binary-tree subset and separate opportunity of identical-copy extensions."""
import os
import sys

import numpy as np

import margin_duplicates as md
from common import REC, digest, read, write, timed
from panel import rows
from report import table

mc = md.mc


def preserves(before,after):
    idx = np.searchsorted(after["keys"],before["keys"])
    if (not np.array_equal(before["active"],after["active"])
            or np.any(idx>=len(after["keys"]))
            or any(before[k].dtype != after[k].dtype or before[k].tobytes()!=after[k][idx].tobytes()
                   for k in ("keys","weight"))):
        raise ValueError("Changed prior observations")


def checked(d,domain):
    original,stamp = mc.state(d,domain)
    key = {"core":"R567a","giant":"R567b"}[domain]
    path = REC/f"results/{key}-{d.name}/verified.json"
    info = read(path)
    if (info["dataset"]!=d.name or info["domain"]!=domain or info["code"]!=digest(md.__file__)
            or info["engine"]!=digest(mc.cm.model.__file__) or info["original"]!=stamp
            or any(digest(path.parent/k)!=v for k,v in info["files"].items())):
        raise ValueError("Duplicate extension does not match frozen binary inference")
    updated = mc.cache(d,key,"weights")
    preserves(original,updated)
    return updated,digest(path)


def ledger(ds,tag="R565"):
    path = REC/f"results/{tag}-{ds}/verified.json"
    r = read(path)
    file = path.parent/"capacity.tsv"
    script = mc.__file__ if tag=="R565" else __file__
    if (r["code"]!=digest(script) or r["dataset"]!=ds
            or digest(file)!=r["files"]["capacity.tsv"]):
        raise ValueError("Capacity record mismatch")
    return list(rows(file)),r["sources"],digest(path)


def confirm(added,before):
    prior = {(r["domain"],r["endpoint"],float(r["threshold"])):r for r in before}
    if len(prior)!=len(before) or len(added)!=len(prior):
        raise ValueError("Unmatched capacities")
    out = []
    for r in added:
        old = prior.pop((r["domain"],r["endpoint"],r["threshold"]))
        differences = {k:r[k]-int(old[k]) for k in ("available","added_fp","corroborated","added")}
        if min(differences.values())<0 or r["max_f1"]<float(old["max_f1"])-1e-13:
            raise ValueError("Unexpected loss")
        out.append(dict(r,**{"further_"+k:v for k,v in differences.items()}))
    return out


def run(ds,dest):
    dest.mkdir()
    clock = {}
    with timed(clock,"read"):
        d = mc.cm.ct.scope.ContextInput(ds)
        p,a = checked(d,"core")
        q,b = checked(d,"giant")
        old = mc.cache(d,"R135","phy")
        features = mc.together(p,q,d.sp)
        before,sources,stamp = ledger(ds)
        if sources!=[digest(REC/f"results/{key}-{ds}/verified.json") for key in ("R564a","R564b")]:
            raise ValueError("Different binary controls")
    with timed(clock,"assess"):
        reference = mc.Dataset(ds)
        if d.ids!=reference.ids or not np.array_equal(d.sp,reference.sp):
            raise ValueError("Unmatched ID lookup")
        out = confirm(mc.evaluate(reference,old,*features),before)
        table(dest/"capacity.tsv",out)
    write(dest/"verified.json",dict(dataset=ds,job=os.environ["SLURM_JOB_ID"],clock=clock,
         sources=[a,b],binary=stamp,code=digest(__file__),
         files={"capacity.tsv":digest(dest/"capacity.tsv")}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
