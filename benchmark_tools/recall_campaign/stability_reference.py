"""R863: independently permute the archived scalar results without loading the inference code."""
from hashlib import sha256
import os
import sys

import numpy as np

from common import REC,HERE,digest,read,task_cpus,write
from report import table
from validation_register import records


def reversed_values(pending,values,width):
    if (len(pending)!=len(values) or width<=0 or
            any(block.ndim!=2 or len(block)!=len(pending[0]) for block in pending)
            or sum(block.shape[1] for block in pending)<width):
        raise ValueError("Invalid panel")
    out = []
    for block,v in zip(pending,values):
        if v.ndim!=1 or len(v)!=int((block>=0).sum()):
            raise ValueError("Inconsistent scalar vector")
        x = np.zeros(block.shape,dtype=v.dtype)
        x[block>=0] = v
        out.append(x)
    matrix = np.concatenate(out,axis=1)[::-1,::-1][:,:width]
    present = np.concatenate(pending,axis=1)[::-1,::-1][:,:width]>=0
    return matrix[present]


def slices(data,plan):
    cursor = 0
    if len({len(x) for x in data.values()})!=1:
        raise ValueError("Inconsistent reference support")
    for i,r in enumerate(plan):
        width = int(r["count"])
        if int(r["step"])!=i or cursor!=int(r["start"]) or width<=0:
            raise ValueError("Invalid score plan")
        hashes = {k:sha256(a[cursor:cursor+width]).hexdigest() for k,a in data.items()}
        if hashes["raw"]!=r["raw"]:
            raise ValueError("Different original raw integers")
        yield dict(step=i,start=cursor,count=width,**hashes)
        cursor += width
    if cursor!=len(data["raw"]):
        raise ValueError("Incomplete slice plan")


def run(label):
    if task_cpus()!=1:
        raise ValueError("Expected one reader")
    folder = REC/"results"/"R809-scalar"
    proof = folder/"verified.json"
    anchor, = records("R810_parity")
    item, = records("R809_jobs",dataset="scalar")
    info = read(proof)
    if (digest(proof)!=anchor["scalar"] or digest(proof)!=item["sha256"] or
            str(info["job"])!=item["job"] or info["dataset"]!="scalar"):
        raise ValueError("Different scalar reference")
    dest = REC/"results"/label
    dest.mkdir()
    def last(kind):
        result = []
        for n in (3,4):
            name = f"block-{n}-{kind}.npy"
            if digest(folder/name)!=info["files"][name]:
                raise ValueError("Mismatched stored inputs")
            result.append(np.load(folder/name,mmap_mode="r"))
        return result
    pending = last("pending")
    if tuple(p.shape for p in pending)!=((234971,17),(234971,10)) or int(anchor["blocks"])!=5:
        raise ValueError("Incorrect reversed layout")
    data = {k:reversed_values(pending,last(k),17) for k in ("raw","norm","eval")}
    plan = records("R852a_steps",repeat="0")
    parts = list(slices(data,plan))
    counts = dict(steps=len(parts),tested=len(data["eval"]),significant=int((data["eval"]<1.e-4).sum()),
                  raw=sha256(data["raw"]).hexdigest(),norm=sha256(data["norm"]).hexdigest(),
                  evalue=sha256(data["eval"]).hexdigest())
    previous, = records("R846_checks",layout="reverse",start="0")
    if (len(parts)!=52 or previous["raw"]!=counts["raw"] or previous["norm"]!=counts["norm"]
            or int(previous["tested"])!=counts["tested"]):
        raise ValueError("Different reversal")
    print(counts,flush=True)
    table(dest/"parts.tsv",parts)
    table(dest/"counts.tsv",[counts])
    write(dest/"verified.json",dict(dataset="qfo",job=os.environ["SLURM_JOB_ID"],script=digest(__file__),
          source=digest(proof),plan=digest(HERE/"R852a_steps.tsv"),
          files={p.name:digest(p) for p in dest.glob("*.tsv")}))


if __name__=="__main__":
    run(sys.argv[1])
