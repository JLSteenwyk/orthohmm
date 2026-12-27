"""R605. Global sparse gene-lineage inference under a fixed inferred species tree."""
import os
import sys

import numpy as np

import hierarchy_verify as hv
import relay_groups as rg
from common import REC, PHY, digest, timed, write, read
from report import table
from screen_graft import mapping

rc,sh,ti = hv.rc,hv.sh,rg.ti


def graph(d,channel):
    _,_,initial,targeted = rg.prior.source(d)
    hits = rg.prior.combined(initial,targeted)
    inputs = dict(targeted=digest(REC/f"results/R053-{d.name}/verified.json"),
                  original=digest(d.out/rg.prior.WORKING/"high_sensitivity_checkpoint/manifest.json"))
    if channel=="relay":
        relay,inputs["relay"] = rg.replay.extra(d.name,d.n,"full",novel=True)
        hits = rg.prior.combined(hits,relay)
    elif channel!="standard":
        raise ValueError(channel)
    return rc.graph(*hits,d.n),inputs,len(hits[0])


def run(ds,dest,channel):
    ti.validate()
    dest.mkdir()
    clock,census = {},[]
    with timed(clock,"graph"):
        folder,stamp = rc.prior("R604",ds)
        if read(folder/"verified.json")["sparse"]!=digest(sh.__file__):
            raise ValueError("Unverified sparse implementation")
        d = rg.prior.Input(ds)
        sym,inputs,h = graph(d,channel)
        inputs["guide"] = digest(d.out/PHY/"species_tree.rooted.nwk")
    with timed(clock,"buckets"):
        lca = mapping(d)
        if len(lca)!=2*(int(d.sp.max())+1)-1:
            raise ValueError("Non-binary production guide requires separate analysis")
        ordered = sh.buckets(d.sp,lca,sym)
        print(len(ordered[0]),"cross-species contacts",flush=True)
        nnz = sym.nnz//2
        del sym
    for method in hv.dense.MODES:
        with timed(clock,method):
            inferred = sh.infer(d.sp,ordered,method)
            size = np.bincount(inferred["lineage"])
            m = inferred["size_a"].astype(np.int64)*inferred["size_b"]
            total = int(m.sum())
            if total!=int(size@(size-1)//2):
                raise ValueError("Missing calls")
            np.savez_compressed(dest/(method+".npz"),**inferred)
            census.append(dict(channel=channel,method=method,records=h,undirected=nnz,
                  cross=len(ordered[0]),mergers=len(m),propagated=total-int(inferred["edges"].sum()),
                  calls=total,groups=int((size>0).sum()),singletons=int((size==1).sum()),
                  max_size=int(size.max()),with_floor=int(m[inferred["floor"]>=.1].sum())))
            print(census[-1],flush=True)
    table(dest/"inference.tsv",census)
    ti.validate()
    write(dest/"verified.json",dict(dataset=ds,channel=channel,clock=clock,job=os.environ["SLURM_JOB_ID"],
          code=digest(__file__),sparse=digest(sh.__file__),parent=stamp,inputs=inputs,
          files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2],sys.argv[3])
