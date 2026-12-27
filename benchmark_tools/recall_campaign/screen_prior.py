"""R577/578. Apply the same intersection and reciprocal guards without new search."""
import os
import sys
import time

import numpy as np
import prior_influence as prior
from common import REC,HERE,digest,read,timed,write
from panel import rows
from report import table

ti,pi = prior.ti,prior.pi


def load(d,mode):
    proof = REC/f"results/R576-{d.name}/verified.json"
    info = read(proof)
    data,_,selected,stamp = pi.pg.inputs(d,mode)
    if (info["dataset"]!=d.name or info["source"]!=stamp
            or info["code"]!=digest(prior.__file__) or info["method"]!=digest(pi.pg.__file__)
            or info["partition"]!=digest(pi.__file__)
            or info["secondary"]!=digest(REC/f"results/R053-{d.name}/verified.json")):
        raise ValueError("Unrecognized intervention archive")
    original = {v["endpoint"]:v for v in rows(HERE/"R570b_capacity.tsv")
                if v["dataset"]==d.name and v["layer"]=="0" and v["mode"]==mode}
    return data["groups"],selected,original,digest(proof)


def nominations(d,g,mode,domain):
    start,c = time.monotonic(),time.process_time()
    signals = ti.cache(d,"R576",mode+"_"+domain+"_votes")
    if not np.array_equal(g,signals["groups"]):
        raise ValueError("Different interventions")
    projections = ti.cache(d,"R576",mode+"_"+domain)
    for base,guard,owner in prior.si.variants(g,signals,projections):
        code = domain+"."+base+"."+guard
        yield code,owner,dict(selection_s=time.monotonic()-start,selection_cpu_s=time.process_time()-c)
        start,c = time.monotonic(),time.process_time()


def select(candidates):
    valid = [r for r in candidates if r["advance"]=="True"]
    if not valid:
        return None
    return min(valid,key=lambda r:(-float(r["mean_F1"]),r["experiment"].startswith("targeted."),
            int(".both." in r["experiment"])-int(".full." in r["experiment"]),r["experiment"]))["experiment"]


def run(ds,dest,mode):
    ti.validate()
    dest.mkdir()
    clock = {}
    with timed(clock,"inputs"):
        d = ti.Dataset(ds)
        baseline = ti.controls(d)[-1]
        g,selected,original,stamp = load(d,mode)
        current = pi.evaluation(d,mode,g,selected)
    with timed(clock,"score"):
        result = []
        for domain in ("primary","targeted"):
            for name,owner,cost in nominations(d,g,mode,domain):
                for item in pi.metrics(d,mode,g,owner,selected,current,baseline):
                    if name=="primary.full.only.all":
                        pi.recheck(item,original[item["endpoint"]])
                    result.append(dict(experiment=name,**item,**cost))
        if len(result)!=36*len(d.refs) or len({v["experiment"] for v in result})!=36:
            raise ValueError("Unbalanced projection")
        table(dest/"scores.tsv",result)
    ti.validate()
    write(dest/"verified.json",dict(dataset=ds,mode=mode,source=stamp,code=digest(__file__),
            job=os.environ["SLURM_JOB_ID"],clock=clock,files={"scores.tsv":digest(dest/"scores.tsv")}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2],sys.argv[3])
