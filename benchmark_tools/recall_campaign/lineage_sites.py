"""R456. Site contrasts on lineage nominations, including unreconciled proposals."""
import os
import sys

import numpy as np
from numba import set_num_threads

import lineage_blocks as protocol
import copy_contrast as method
from common import HERE,REC,digest,timed,read,write,task_cpus
from panel import rows
from partial_review import source
from report import table
from screen_combine import cache


def check(keys,values,prior,old):
    a,b,c = np.intersect1d(keys,old["keys"],assume_unique=True,return_indices=True)
    if (np.any(np.diff(keys)<=0) or len(a)!=prior.sum() or
            not np.array_equal(keys[prior],a) or not np.array_equal(values[b],old["values"][c])):
        raise ValueError("Different overlapping site results")


def compute(d,graph,z):
    order = method.assignment(z["keys"],graph["membership"],d.n)
    records = [r for r in rows(HERE/"R453_inventory.tsv") if r["dataset"]==d.name]
    names = list(d.ids)
    data = np.full((len(z["keys"]),6),np.nan,np.float32)
    report = []
    stored = {}
    for j,case in enumerate(records):
        block = order.pop(j,[])
        if len(block)!=int(case["selected"]):
            raise ValueError("Wrong source index")
        if not len(block):
            continue
        key,i = case["tag"],int(case["index"])
        if key not in stored:
            base = REC/f"results/{key}-{d.name}"
            job, = (r for r in rows(HERE/f"{key}_jobs.tsv") if r["dataset"]==d.name)
            source(base,job["sha256"])
            stored[key] = base,read(base/"records.json")
        folder,groups = stored[key]
        tree = read(folder/"checkpoints"/f"Family{i:07d}.json")
        if tree["rooted_tree_sha256"]!=case["rooted"] or tree["raw_tree_sha256"]!=case["raw"]:
            raise ValueError("Changed tree")
        note = dict(tag=key,index=i,previous=int(z["prior"][block].sum()))
        data[block] = method.run_family(d,names,folder,i,groups[i],z["keys"][block],note)
        report.append(note)
        if j%100==0:
            print(j,len(records),flush=True)
    if order or not np.isfinite(data).all():
        raise ValueError("Partial coverage")
    return data,report


def run(name,dest):
    method.validate()
    set_num_threads(task_cpus())
    dest.mkdir()
    clock = {}
    with timed(clock,"inputs"):
        d = method.Input(name)
        sha,graph = protocol.guide.inputs(name)
        job, = (r for r in rows(HERE/"R453_jobs.tsv") if r["dataset"]==name)
        folder = REC/f"results/R453-{name}"
        manifest = source(folder,job["sha256"])
        if manifest["code"]!=digest(protocol.__file__) or manifest["source"]!=sha:
            raise ValueError("Unrecognized blocks")
        with np.load(folder/"evidence.npz") as f:
            z = dict(f)
    with timed(clock,"paired"):
        values,report = compute(d,graph,z)
    with timed(clock,"replay"):
        check(z["keys"],values,z["prior"],cache(d,"R439","external"))
        table(dest/"alignment.tsv",report)
        np.savez_compressed(dest/"sites.npz",keys=z["keys"],values=values)
    write(dest/"verified.json",dict(job=os.environ["SLURM_JOB_ID"],clock=clock,dataset=name,
          code=digest(__file__),method=digest(method.__file__),input=job["sha256"],
          files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
