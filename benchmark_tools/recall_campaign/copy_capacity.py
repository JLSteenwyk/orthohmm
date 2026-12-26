"""R403: separate missing co-orthologs from competing partner assignments in development."""
import os
import sys

import numpy as np

import hierarchy as model
from common import HERE,REC,digest,timed,write
from flow_capacity import ceiling
from panel import rows
from partial_review import source
from reference import Dataset, contains
from report import table
from scores import Outcome
from screen_combine import cache


def directions(sp, keys, query):
    """Number of query endpoints with another partner in the other endpoint's species."""
    n = len(sp)
    a,b = np.divmod(query,n)
    x,y = np.divmod(keys,n)
    keep = np.zeros(n,bool)
    keep[a] = keep[b] = True
    i,j = keep[x],keep[y]
    u,v = np.r_[x[i],y[j]],np.r_[y[i],x[j]]
    width = int(sp.max())+1
    codes = np.unique((u*width + sp[v])*n+v)

    def other(l,r):
        ids = (l*width+sp[r])*n
        count = np.searchsorted(codes,ids+n)-np.searchsorted(codes,ids)
        return (count > contains(codes,ids+r).astype(int)).astype(np.int8)

    return other(a,b)+other(b,a)


def views(r,base,meta,parts,locked):
    before = Outcome(r,pairs=base["keys"])
    family = meta["membership"]
    miss = (r.positive & r.eligible & ~before.tp &
            (family[r.x]>=0) & (family[r.x]==family[r.y]))
    keys = r.keys[miss]
    unique_reference = np.unique(r.keys[r.positive&r.eligible])
    multiplicity = directions(r.sp,unique_reference,keys)
    fixed = directions(r.sp,base["keys"],keys)
    linked = {name:contains(part,keys) for name,part in parts.items()}
    competition = {name:directions(r.sp,part,keys) for name,part in parts.items()}
    flags = dict(tree=contains(meta["tree"],keys), hmm=contains(meta["keys"],keys),
                 rule=contains(locked,keys), **linked)
    flags.update({name+"_busy":busy>0 for name,busy in competition.items()})
    flags["outside"] = ~(linked["balanced"]|linked["peak"])
    flags["blocked"] = flags["outside"] & (flags["balanced_busy"]|flags["peak_busy"])
    flags["tree_blocked"] = flags["blocked"]&flags["tree"]
    for group,definition in (("reference",multiplicity),("native",fixed),
                              ("outside",flags["outside"].astype(int))):
        for number in np.unique(definition):
            subset = definition==number
            mask = np.zeros_like(miss)
            mask[miss] = subset
            yield dict(endpoint=r.name,axis=group,level=int(number),
                       **ceiling(r,before,mask),**{k:int(v[subset].sum()) for k,v in flags.items()})


def run(dest):
    model.prior.validate()
    dest.mkdir()
    timing = {}
    with timed(timing,"load"):
        graph,meta = model.inputs("qfo")
        d = Dataset("qfo")
        base = cache(d,"R135","phy")
        proof = {"R400":graph}
        for tag in ("R401","R396"):
            job, = (r for r in rows(HERE/(tag+"_jobs.tsv")) if r["dataset"]=="qfo")
            source(REC/("results/"+tag+"-qfo"),job["sha256"])
            proof[tag] = job["sha256"]
        parts = {p:cache(d,"R401",p)["keys"] for p in model.MODES}
        locked = cache(d,"R396","locked")["keys"]
        if np.any(np.diff(locked)<=0):
            raise ValueError("Unsorted proposed keys")
    with timed(timing,"audit"):
        output = [v for r in d.refs for v in views(r,base,meta,parts,locked)]
        bounds = list(rows(HERE/"R400_bounds.tsv"))
        for r in d.refs:
            expected, = (int(a["available"]) for a in bounds
                         if a["channel"]=="parent" and a["endpoint"]==r.name)
            for axis in ("reference","native","outside"):
                if sum(a["available"] for a in output if a["axis"]==axis and a["endpoint"]==r.name)!=expected:
                    raise ValueError("Miss partition mismatch")
        table(dest/"copies.tsv",output)
    write(dest/"verified.json",dict(dataset="qfo",job=os.environ["SLURM_JOB_ID"],
        code=digest(__file__),inputs=proof,clock=timing,files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1])
