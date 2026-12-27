"""R846. Check permutation transport directly against every archived integer."""
import os
import sys
import numpy as np

from common import REC,digest,task_cpus,write
from report import table
import stock_parity as p


def originals(model):
    raw = np.zeros(model["choice"].shape,np.int32)
    folder,ticket,stamp = p.design.verified("R809","native")
    if stamp!=model["native"]:
        raise ValueError("Different anchor")
    start = 0
    while start<len(model["taxa"]):
        k = start//17
        pending = np.load(folder/f"block-{k}-pending.npy",mmap_mode="r")
        r,c = np.nonzero(pending>=0)
        cols = np.asarray(model["taxa"][start:start+pending.shape[1]])
        raw[r,cols[c]] = np.load(folder/f"block-{k}-raw.npy",mmap_mode="r")
        start += len(cols)
    if not np.array_equal(raw>0,model["choice"]>=0):
        raise ValueError("Missing integers")
    return raw


def evaluate(d,raw,model,tag):
    from secondary_layout import layouts,material
    order,taxa,width = layouts(tag,len(model["genes"]),model["taxa"])
    q,db,lookup = material(model,order)
    for i in range(0,len(taxa),width):
        cols = taxa[i:i+width]
        ix = np.ix_(order,cols)
        chosen = model["choice"][ix]
        pending = np.where(chosen<0,-1,lookup[chosen]).astype(np.int32)
        r,c = np.nonzero(pending>=0)
        expected = raw[ix][r,c]
        normalized = model["norm"][ix][r,c]
        scale = np.sqrt(q.lengths[r].astype(float)*db.lengths[pending[r,c]])
        inv = np.rint(normalized*scale).astype(np.int32)
        bad = expected/scale!=normalized
        print(tag,i,len(r),"raw",int((inv!=expected).sum()),"inexact",int(bad.sum()),flush=True)
        for j in np.flatnonzero(bad)[:3]:
            a,b = order[r[j]],cols[c[j]]
            x,y = model["genes"][a],chosen[r[j],c[j]]
            print(j,a,b,x,y,d.sp[y],q.lengths[r[j]],db.lengths[pending[r[j],c[j]]],
                  model["lengths"][x],model["lengths"][y],scale[j],inv[j],expected[j],
                  normalized[j],expected[j]/scale[j],flush=True)
        yield dict(layout=tag,start=i,width=len(cols),tested=len(r),raw_diff=int((inv!=expected).sum()),
                   norm_diff=int(bad.sum()),raw=p.sha(expected),norm=p.sha(normalized),scale=p.sha(scale))


def run(label):
    if task_cpus()!=1:
        raise ValueError("Unexpected resource check")
    dest = REC/"results"/label
    dest.mkdir()
    from secondary_layout import __file__ as mover
    d = p.design.Dataset("qfo")
    model = p.canonical(d)
    raw = originals(model)
    entries = [r for tag in ("reverse","packed") for r in evaluate(d,raw,model,tag)]
    table(dest/"checks.tsv",entries)
    write(dest/"verified.json",dict(dataset="qfo",job=os.environ["SLURM_JOB_ID"],script=digest(__file__),
          anchor=model["native"],input=digest(mover),files={"checks.tsv":digest(dest/"checks.tsv")}))


if __name__=="__main__":
    run(sys.argv[1])
