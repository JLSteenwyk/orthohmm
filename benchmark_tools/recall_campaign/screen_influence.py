"""R573/574. Whole source and reciprocal checks on perturbation-stable HMM unions."""
import os
import sys
import time

import numpy as np
import partition_influence as pi
from common import REC, digest, read, timed, write
from panel import rows
from report import table

ti = pi.ti


def variants(g,features,projections):
    a,b = g[features["x"]],g[features["y"]]
    if np.any(a==b):
        raise ValueError("Within-source nominations")
    for name,owner in projections.items():
        if not np.array_equal(owner[owner],owner) or np.any(owner>np.arange(len(owner))):
            raise ValueError("Not a canonical partition")
        yield name,"all",owner
        cross = owner[a]==owner[b]
        for kind,required in (("reciprocal",0.),("margin",.15)):
            ok = cross & features["reciprocal"] & (features["gap"]>=required)
            incident = np.zeros(len(owner),bool)
            incident[a[ok]] = incident[b[ok]] = True
            fail = np.zeros(len(owner),bool)
            fail[owner[~incident]] = True
            keep = ~fail[owner]
            projected = np.where(keep,owner,np.arange(len(owner),dtype=owner.dtype))
            if np.any(keep & ~incident) or not np.array_equal(projected[projected],projected):
                raise ValueError("Incomplete guard")
            yield name,kind,projected


def load(d,mode):
    path = REC/f"results/R572-{d.name}/verified.json"
    record = read(path)
    data,_,selected,stamp = pi.pg.inputs(d,mode)
    prior = REC/f"results/R571-{d.name}/verified.json"
    if (record["dataset"]!=d.name or record["source"]!=digest(prior)
            or read(prior)["source"]!=stamp or record["code"]!=digest(pi.__file__)
            or digest(path.parent/"capacity.tsv")!=record["files"]["capacity.tsv"]):
        raise ValueError("Support receipt changed")
    results = {(v["arm"],v["endpoint"]):v for v in rows(path.parent/"capacity.tsv") if v["mode"]==mode}
    return data,selected,ti.cache(d,"R572",mode),results,digest(path)


def run(ds,dest,mode):
    ti.validate()
    dest.mkdir()
    clock = {}
    with timed(clock,"inputs"):
        d = ti.Dataset(ds)
        baseline = ti.controls(d)[-1]
        signals,selected,partitions,before,stamp = load(d,mode)
        current = pi.evaluation(d,mode,signals["groups"],selected)
    with timed(clock,"score"):
        result = []
        t,c = time.monotonic(),time.process_time()
        for base,guard,owner in variants(signals["groups"],signals,partitions):
            costs = dict(wall_s=time.monotonic()-t,cpu_s=time.process_time()-c)
            for item in pi.metrics(d,mode,signals["groups"],owner,selected,current,baseline):
                orig = before[base,item["endpoint"]]
                if guard=="all":
                    pi.recheck(item,orig,"extra_pairs","joins")
                if (item["available"]>int(orig["available"])
                        or item["vs_selected_added_fp"]>int(orig["vs_selected_added_fp"])):
                    raise ValueError("Veto created new calls")
                result.append(dict(experiment=base+"."+guard,**item,**costs))
            t,c = time.monotonic(),time.process_time()
        if len(result)!=24*len(d.refs) or len({v["experiment"] for v in result})!=24:
            raise ValueError("Unbalanced projection")
        table(dest/"scores.tsv",result)
    ti.validate()
    write(dest/"verified.json",dict(dataset=ds,mode=mode,source=stamp,code=digest(__file__),
            job=os.environ["SLURM_JOB_ID"],clock=clock,files={"scores.tsv":digest(dest/"scores.tsv")}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2],sys.argv[3])
