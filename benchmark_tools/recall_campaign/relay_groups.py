"""R600. Project genuinely new HMM winners onto the existing intact source graph."""
import os
import sys

import numpy as np

from common import REC, digest, timed, write
import prior_influence as prior
import relay_replay as replay
import relay_capacity as rc
from report import table

ti = prior.ti
CHANNELS = ("full","mutual")


def novelty(n,hits,signals):
    x,y = signals["x"].astype(np.int64),signals["y"].astype(np.int64)
    k = hits[0].astype(np.int64)*n+hits[1]
    if np.any(np.diff(k)<=0):
        raise ValueError("Relay channel is not in increasing directed order")
    if not len(k):
        return np.zeros(len(x),bool)
    new = ti.contains(k,x*n+y)
    new |= signals["reciprocal"] & ti.contains(k,y*n+x)
    return new


def build(mode,sp,original,scope,groups,union,addition):
    signals,stats = prior.rebuild(mode,sp,original,scope,groups,union)
    projections,_ = prior.influence(mode,signals,signals["owner"],sp,"primary")
    signals["novel"] = novelty(len(sp),addition,signals)
    if len(projections)!=4:
        raise ValueError("Insufficient intervention contrasts")
    return signals,projections,dict(**stats,support=int(signals["novel"].sum()),
                                   directions=len(addition[0]))


def run(ds,dest):
    ti.validate()
    dest.mkdir()
    clock,rows = {},[]
    with timed(clock,"input"):
        d = prior.Input(ds)
        seq,phy,initial,targeted = prior.source(d)
        hits = prior.combined(initial,targeted)
        _,audit = rc.prior("R598",ds)
        _,parent = rc.prior("R597",ds)
        chosen = digest(REC/f"results/R570b-{ds}/verified.json")
    for kind in CHANNELS:
        with timed(clock,"channel_"+kind):
            addon,ticket = replay.extra(ds,d.n,kind,novel=True)
            if ticket!=parent:
                raise ValueError("Wrong R597 source")
            union = prior.combined(hits,addon)
        for mode,original,bound in (("seq",seq,seq),("phy",phy,d.can)):
            name = mode+"_"+kind
            with timed(clock,name):
                base = ti.cache(d,"R570b",mode+"0")
                g = base["groups"]
                signals,versions,census = build(mode,d.sp,original,bound,g,union,addon)
                np.savez_compressed(dest/(name+".npz"),**versions)
                np.savez_compressed(dest/(name+"_votes.npz"),**signals)
                rows.append(dict(mode=mode,channel=kind,**census))
                print(rows[-1],flush=True)
        del union
    table(dest/"census.tsv",rows)
    ti.validate()
    write(dest/"verified.json",dict(dataset=ds,clock=clock,job=os.environ["SLURM_JOB_ID"],
          code=digest(__file__),audit=audit,parent=parent,chosen=chosen,
          method=digest(prior.__file__),extra=digest(replay.__file__),
          files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
