"""R592: read back R591 and bound recall without assuming a feasible global matching."""
import os
import sys

import numpy as np

import insertion_offers as io
from common import REC,digest,read,timed,write
from panel import ENDPOINTS,rows
from report import table

mc = io.mc


def ledger(name):
    path = REC/f"results/R591-{name}/verified.json"
    record = read(path)
    if (record["dataset"]!=name or record["code"]!=digest(io.__file__)
            or record["engine"]!=digest(io.ct.__file__)
            or record["source"]!=digest(REC/f"results/R568-{name}/verified.json")
            or record["prior"]!=digest(REC/f"results/R135-{name}/verified.json")
            or any(digest(path.parent/k)!=v for k,v in record["files"].items())):
        raise ValueError("Invalid insertion ledger")
    return digest(path)


def roster(ds):
    folder = REC/f"results/R592-{ds}"
    value = read(folder/"verified.json")
    if (value["dataset"]!=ds or value["source"]!=ledger(ds)
            or digest(folder/"capacity.tsv")!=value["files"]["capacity.tsv"]
            or value["code"]!=digest(__file__)):
        raise ValueError("Changed bound")
    return list(rows(folder/"capacity.tsv")),digest(folder/"verified.json")


def possible(records):
    maximum = []
    for channel in io.CHANNELS:
        part = [r for r in records if r["channel"]==channel and r["kind"]=="all"]
        if len(part)!=5 or {r["endpoint"] for r in part}!=set(ENDPOINTS):
            raise ValueError("Incomplete opportunity")
        maximum.append(sum(float(r["max_gain"]) for r in part)/5)
    return max(maximum)>=.002


def allowed(offer,kind):
    keep = {"all":np.ones_like(offer["count"],bool),
            "rectangular":offer["count"]==offer["total"],
            "partial":offer["count"]<offer["total"]}[kind]
    return np.unique(offer["keys"][np.repeat(keep,offer["count"])])


def validate(space,data,source):
    n = space.n
    a,b = data["host"],data["guest"]
    count = data["count"]
    x,y = np.divmod(data["keys"],n)
    if (np.any(count<=0) or np.any(a==b) or np.any(a>=n) or np.any(b>=n)
            or np.any(count>data["total"]) or np.any(np.diff(a*n+b)<=0)
            or not np.array_equal(data["total"],space.size[a]*space.size[b])
            or np.any(count%space.size[b]) or count.sum()!=len(x)
            or not mc.contains(source,data["keys"]).all()
            or np.any(space.sp[x]==space.sp[y]) or np.any(x>=y)):
        raise ValueError("Invalid nomination")
    left,right = np.repeat(a,count),np.repeat(b,count)
    host = np.where(space.unit[x]==left,x,y)
    guest = np.where(space.unit[y]==right,y,x)
    if (np.any(space.unit[host]!=left) or np.any(space.unit[guest]!=right)
            or np.any(host==guest) or np.any(guest<0)):
        raise ValueError("Invalid orientation")
    # Compare each row to every gene of the designated guest exactly once.
    codes,gaps = np.unique(host*n+right,return_counts=True)
    if (np.any(gaps!=space.size[codes%n]) or len(np.unique(host*n+guest))!=len(host)):
        raise ValueError("Not a complete guest")


def run(ds,dest):
    dest.mkdir()
    clock,results = {},[]
    with timed(clock,"inputs"):
        d = mc.Dataset(ds)
        proof = ledger(ds)
        channels,_ = io.channels(d)
        old = mc.cache(d,"R135","phy")
        g = old["groups"]
        space = io.Atoms(g,old["keys"],d.sp)
        bases = [mc.Outcome(r,pairs=old["keys"]) if r.qfo else mc.Outcome(r,groups=g) for r in d.refs]
    for channel in io.CHANNELS:
        with timed(clock,channel):
            offer = mc.cache(d,"R591",channel)
            validate(space,offer,channels[channel])
            for kind in ("all","rectangular","partial"):
                contacts = allowed(offer,kind)
                new,merges = mc.cc.grow(g,contacts)
                for ref,base in zip(d.refs,bases):
                    after = mc.addition(ref,base,contacts) if ref.qfo else mc.Outcome(ref,groups=new)
                    change = after.change(base)
                    if change["lost_tp"] or change["removed_fp"]:
                        raise ValueError("Loss in relaxation")
                    results.append(dict(endpoint=ref.name,channel=channel,kind=kind,contacts=len(contacts),
                           joins=merges,**after.summary,**change,**mc.ceiling(ref,base,after.tp)))
    table(dest/"capacity.tsv",results)
    write(dest/"verified.json",dict(dataset=ds,job=os.environ["SLURM_JOB_ID"],clock=clock,
              code=digest(__file__),source=proof,files={"capacity.tsv":digest(dest/"capacity.tsv")}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
