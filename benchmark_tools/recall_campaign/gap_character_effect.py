"""R533. Coverage and optimistic limits of aligned tract evidence on fixed proposals."""
import os
import sys

import numpy as np

import contrast_effect as baseline
import gap_characters as gc
from common import REC,HERE,digest,read,timed,write
from flow_capacity import ceiling
from panel import rows
from report import table
from reference import Dataset,contains
from scores import Outcome
from screen_combine import cache
from screen_inparalogs import addition


def load(d,source,kind):
    folder=REC/f"results/R532-{d.name}"
    meta=read(folder/"verified.json")
    if meta["code"]!=digest(gc.__file__) or meta["roster"]!=baseline.inputs(d.name):
        raise ValueError("Different tract inputs")
    model=baseline.external if kind=="external" else baseline.internal
    z=model(d,source)
    tracts=cache(d,"R532",kind)
    loc=np.searchsorted(tracts["keys"],z["keys"])
    if not np.array_equal(tracts["keys"][loc],z["keys"]):
        raise ValueError("Not a subset of the same proposals")
    z["gap"]=tracts["values"][loc]
    gc.validate(z["gap"])
    return z


def masks(counts):
    shared,distinguishes,both,different,opposed,covered=counts.T
    return dict(all=covered>=0,covered=covered>0,unobserved=covered==0,shared=shared>0,
        different=different>0,distinguishes=distinguishes>0,bilateral=both>0,
        repeated=distinguishes>=2,opposition=opposed>0,opposing_excess=opposed>distinguishes,
        supported=(shared>0)&(opposed==0),exclusive=(distinguishes>0)&(opposed==0),
        consensus=(distinguishes>=2)&(opposed==0),veto=opposed==0,majority=opposed<=distinguishes)


def evaluate(d,before,kind,z,controls):
    for layer,use in (("all",np.ones(len(z["keys"]),bool)),("strict",z["strict"]),
                      ("mutual",z["strict"]&z["rbh"])):
        for criterion,take in masks(z["gap"]).items():
            keys=z["keys"][take&use]
            for r,old in zip(d.refs,before,strict=True):
                out=addition(r,old,keys)
                bound=ceiling(r,old,contains(keys,r.keys))
                change=out.change(old)
                if change["added_tp"]!=bound["available"]:
                    raise ValueError("Inconsistent maximum")
                if criterion=="all":
                    baseline_row=controls[kind,layer,r.name]
                    matched=dict(**out.summary,**change,proposed=len(keys))
                    if any(float(baseline_row[k])!=float(v) for k,v in matched.items() if v is not None):
                        raise ValueError("Mismatched R440")
                yield dict(kind=kind,layer=layer,criterion=criterion,endpoint=r.name,proposed=len(keys),
                           **out.summary,**change,**bound)


def run(dest):
    gc.model.validate()
    dest.mkdir()
    clock={}
    with timed(clock,"input"):
        d=Dataset("qfo")
        source=cache(d,"R135","phy")
        before=[Outcome(r,pairs=source["keys"]) for r in d.refs]
        controls={(s["kind"],s["layer"],s["endpoint"]):s for s in rows(HERE/"R440_scores.tsv")
                    if s["criterion"]=="all"}
    total=[]
    for kind in ("external","internal"):
        with timed(clock,kind):
            z=load(d,source,kind)
            total.extend(evaluate(d,before,kind,z,controls))
    table(dest/"scores.tsv",total)
    write(dest/"verified.json",dict(dataset="qfo",job=os.environ["SLURM_JOB_ID"],clock=clock,
          code=digest(__file__),source=digest(REC/"results/R532-qfo/verified.json"),
          files={"scores.tsv":digest(dest/"scores.tsv")}))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1])
