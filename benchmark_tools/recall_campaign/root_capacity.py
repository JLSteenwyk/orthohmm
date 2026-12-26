"""R527. Compare unattainable recall-only opportunity with full root closure."""
import os
import sys

import numpy as np
import challenge_roots as c
from common import HERE,REC,digest,read,write,timed
from flow_capacity import ceiling
from panel import rows
from reference import Dataset,contains
from report import table
from scores import Outcome
from screen_graft import plus


def sources(d):
    folder=REC/f"results/R526-{d.name}"
    receipt=read(folder/"verified.json")
    if (receipt["code"]!=digest(c.__file__) or receipt["dataset"]!=d.name or
        receipt["labels"]!=digest(REC/f"results/R135-{d.name}/phy.npz") or
        any(digest(folder/f)!=v for f,v in receipt["files"].items())):
        raise ValueError("Different nomination")
    p=dict(np.load(folder/"pairs.npz"))
    old=c.cache(d,"R135","phy")
    g=old["groups"]
    n=len(g)
    count=np.bincount(g)
    if (n!=len(d.sp) or np.any(np.diff(p["x"].astype(np.int64)*n+p["y"])<=0)
        or np.any(p["x"]>=p["y"]) or not np.array_equal(count[p["x"]],p["size_x"])
        or not np.array_equal(count[p["y"]],p["size_y"])):
        raise ValueError("Incorrect source")
    return old,p,digest(folder/"verified.json")


def joint(g,x,y):
    if len(np.unique(np.r_[x,y]))!=2*len(x):
        raise ValueError("Not independent")
    target=np.arange(g.max()+1,dtype=np.int32)
    target[y]=x
    members=np.zeros(len(target),bool)
    members[x]=members[y]=True
    return target[g],members[g]


def assess(ref,g,prior,p):
    x,y=g[ref.x],g[ref.y]
    link=np.minimum(x,y).astype(np.int64)*len(g)+np.maximum(x,y)
    code=p["x"].astype(np.int64)*len(g)+p["y"]
    for layer,scope,include in c.layers(p):
        inside=ref.eligible&contains(code[include],link)
        limits=ceiling(ref,prior,inside)
        possible=ref.positive&inside&~prior.tp
        base=dict(endpoint=ref.name,layer=layer,scope=scope,proposals=int(include.sum()),
                  **limits,affected_families=int(np.unique(ref.fi[possible]).size))
        if layer=="union":
            # Sources can have distinct partners in the two layers. No
            # transitive merges; report only the opportunity for direct links.
            yield base
            continue
        groups,changed=joint(g,p["x"][include],p["y"][include])
        outcome=(plus(ref,prior,g,groups,changed) if ref.qfo else Outcome(ref,groups=groups))
        diff=outcome.change(prior)
        if (diff["lost_tp"] or diff["removed_fp"] or diff["added_tp"]!=limits["available"]
            or not np.array_equal(outcome.tp,possible|prior.tp)):
            raise ValueError("Inconsistent cross-root projection")
        yield dict(**base,**outcome.summary,**diff)


def run(ds,dest):
    c.source.validate()
    dest.mkdir()
    clock={}
    with timed(clock,"input"):
        d=Dataset(ds)
        old,p,stamp=sources(d)
        g=old["groups"]
        expected={r["endpoint"]:r for r in rows(HERE/"R135_scores.tsv") if r["mode"]=="phy"}
    observed=[]
    for r in d.refs:
        with timed(clock,r.name):
            prior=Outcome(r,pairs=old["keys"]) if r.qfo else Outcome(r,groups=g)
            if any(float(expected[r.name][k])!=prior.summary[k]
                    for k in ("tp","fp","fn","precision","recall","f1")):
                raise ValueError("Different production control")
            observed.extend(assess(r,g,prior,p))
    table(dest/"bounds.tsv",observed)
    write(dest/"verified.json",dict(dataset=ds,job=os.environ["SLURM_JOB_ID"],clock=clock,
        code=digest(__file__),source=stamp,files={"bounds.tsv":digest(dest/"bounds.tsv")}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
