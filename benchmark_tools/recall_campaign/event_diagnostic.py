"""R425. Adjudicated opportunities, stratified; not a proposed output."""
from collections import Counter
import os
import sys

import numpy as np

import event_rates as design
from common import HERE,REC,digest,timed,write
from panel import rows
from partial_review import source
from reference import Dataset,contains
from report import table
from scores import Outcome
from screen_combine import cache
from screen_inparalogs import addition
from seq_ambiguity import questions
from stress_cli import validate


def cohort(d):
    r, = (v for v in rows(HERE/"R424_jobs.tsv") if v["dataset"]==d.name)
    path = REC/f"results/R424-{d.name}"
    metadata = source(path,r["sha256"])
    if metadata["code"]!=digest(design.__file__) or metadata["source"]!=digest(design.replay.__file__):
        raise ValueError("Different tree evidence")
    linked,graph = design.replay.model.inputs(d.name)
    with np.load(path/"rates.npz") as bundle:
        z = dict(bundle)
    check = cache(d,"R394","input")
    if (not np.array_equal(z["keys"],check["keys"]) or not np.array_equal(z["strict"],check["features"][:,0]>0)
        or linked!=metadata["input"] or not np.array_equal(d.sp,graph["sp"])):
        raise ValueError("Different strict tree calls")
    z["rbh"] = contains(graph["rbh"],z["keys"])
    z["direct"] = contains(graph["keys"],z["keys"])
    if np.any(z["rbh"] & ~z["direct"]):
        raise ValueError("Unexpected matches")
    return z


def bins(rates):
    if not np.isfinite(rates).all() or np.any((rates<0)&(rates!=-1.)):
        raise ValueError("Malformed rates")
    return np.where(rates<0,-1,np.searchsorted([.5,1.,1.5,2.],rates,side="left"))


def strata(z):
    strict,inside = z["strict"],z["inside"]
    for key in ("local","split","global_rate"):
        groups = bins(z[key])
        for name,keep in (("all",np.ones(len(strict),bool)),("strict",strict),("uncertain",~strict),
                 ("strict_inside",strict&inside),("strict_competitor",strict&~inside),
                 ("strict_rbh",strict&z["rbh"]),("strict_direct",strict&z["direct"]),
                 ("strict_no_hit",strict&~z["direct"]),("strict_dense",strict&(z["votes"]>=5))):
            for j in range(-1,5):
                yield key,name,j,(groups==j)&keep


def concentration(z,idx):
    events = Counter(zip(z["source"][idx],z["event"][idx],strict=True))
    return len(events),max(events.values(),default=0)


def diagnostic(d,z):
    control = cache(d,"R135","phy")
    keys = z["keys"]
    consider = ~contains(control["keys"],keys)
    records = []
    for r in d.refs:
        before = Outcome(r,pairs=control["keys"])
        new = keys[consider]
        scored = Outcome(r,pairs=new)
        positive,negative = questions(r,scored)
        tp,fp = [np.searchsorted(keys,v) for v in (positive,negative)]
        if not np.array_equal(keys[tp],positive) or not np.array_equal(keys[fp],negative):
            raise ValueError("Unexpected evidence")
        # Native uncertainty and number of new calls count all copies, not just labeled pairs.
        for key,kind,zone,mask in strata(z):
            select = mask&consider
            hits,wrong = tp[select[tp]],fp[select[fp]]
            res = addition(r,before,keys[select])
            diff = res.change(before)
            if len(hits)!=diff["added_tp"] or len(wrong)!=diff["added_fp"]:
                raise ValueError("Unverified diagnostic")
            et,mt = concentration(z,hits)
            ef,mf = concentration(z,wrong)
            records.append(dict(endpoint=r.name,axis=key,scope=kind,zone=zone,
                           extra=int(select.sum()),true_events=et,max_true=mt,false_events=ef,
                           max_false=mf,**res.summary,**diff))
    return records


def run(dest):
    validate()
    dest.mkdir()
    clock = {}
    with timed(clock,"input"):
        d = Dataset("qfo")
        z = cohort(d)
    with timed(clock,"calibration"):
        table(dest/"scores.tsv",diagnostic(d,z))
    write(dest/"verified.json",dict(dataset=d.name,job=os.environ["SLURM_JOB_ID"],clock=clock,
          code=digest(__file__),parent=digest(HERE/"R424_jobs.tsv"),
          files={"scores.tsv":digest(dest/"scores.tsv")}))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1])
