"""R758. Assemble paired family counts; no references in the portable sufficient statistics."""
import hashlib
import os
import sys

import numpy as np

from common import ARCHIVE, HERE, REC, digest, read, write
import expansion_intervals as ci
import expansion_layers as layers
import expansion_outcomes as base
from panel import rows
from report import table
import ygob_attribution


INITIAL = "c768adb3da94cb83d974397215f47be90196c0fd2d94682584c25ebf9a81050d"
UPDATED = "bd49c4d89ef56226529a8dccb951ea697c129b9fb8e63850741c71d9c028e451"


def measured(d,ep,refset):
    names = {v:k for k,v in ci.NATIVE.items()}
    panel = dict()
    def observe(cell,g,calls,source):
        if d.name=="ygob":
            summary,counts = layers.pillars(d,g,*refset)
        else:
            ref, = [r for r in d.refs if r.name==ep]
            result = (base.Outcome(ref,pairs=calls) if ref.qfo and calls is not None
                      else base.Outcome(ref,groups=g))
            summary,counts = result.summary,result.counts
        base.checked(cell,ep,dict(**summary,groups=len(np.unique(g)),singletons=int((np.bincount(g)==1).sum())))
        key = names[cell]
        if key in panel:
            raise ValueError("Duplicate call")
        panel[key] = counts
    for record in base.products(d):
        observe(*record)
    for cell,job,arm in ((ci.B,"R663","original"),(ci.C,"R664","expanded")):
        observe(cell,*base.read_phy(d,job,arm,layers.cross.guides.__file__))
    return panel


def controls(d,ep,refset,panel):
    if refset is not None:
        scores = ygob_attribution.comparator(*refset)
        for k,name in ci.PILLARS.items():
            entries = sorted(scores[name]["records"],key=lambda r:r["pillar"])
            if [r["pillar"] for r in entries]!=sorted(refset[0]):
                raise ValueError("Pillar pairing")
            panel[k] = np.array([[v[f] for f in layers.COUNTS] for v in entries],float)
        return np.ones(len(entries))
    ref, = [r for r in d.refs if r.name==ep]
    w = ref.weights
    for label,keys in (("R668",dict(RS="OrthoHMM2-Seq",RP="OrthoHMM2-Phy",**ci.EXTERNAL)),
                       ("R694b",dict(S="OrthoHMM2-Seq",D="OrthoHMM2-Phy"))):
        data = list(rows(HERE/(label+"_units.tsv")))
        for k,name in keys.items():
            values = [v for v in data if v["endpoint"]==ep and v["configuration"]==name]
            if ([int(v["index"]) for v in values]!=list(range(len(w))) or
                    not np.array_equal([float(v["weight"]) for v in values],w)):
                raise ValueError("Unmatched reference")
            counts = np.array([[float(v[f]) for f in layers.COUNTS] for v in values])
            if k in panel and not np.array_equal(counts,panel[k]):
                raise ValueError("Changed counts")
            panel[k] = counts
    return w


def policies(ds,table):
    folder = REC/f"results/R756-{ds}"
    stamp = folder/"verified.json"
    receipt = read(stamp)
    script = INITIAL if ds in ("ob","three") else UPDATED
    if (receipt["dataset"]!=ds or receipt["script"]!=script or digest(layers.__file__)!=UPDATED
            or any(digest(folder/k)!=v for k,v in receipt["files"].items())):
        raise ValueError("Wrong policy counts")
    with np.load(folder/"units.npz",allow_pickle=False) as evidence:
        if set(evidence.files)!=set(ci.CROSS):
            raise ValueError("Inconsistent root-only arms")
        for key,cell in ci.ROOT.items():
            table[key] = evidence[cell]
    return digest(stamp)


def run(name):
    ds = name.split("-")[1]
    dest = REC/"results"/name
    dest.mkdir()
    d = base.dataset(ds)
    ep = ci.ENDPOINTS[ds]
    refset = base.yeast.ygob.preflight(ARCHIVE)[-2:] if ds=="ygob" else None
    data = measured(d,ep,refset)
    w = controls(d,ep,refset,data)
    sha = policies(ds,data)
    counts = np.stack([data[key] for key in ci.LABELS],axis=1).astype(float)
    units = list(ci.contract(counts,w))
    compact,weight,freq = ci.expand(units)
    for field,base_data in ((compact,counts),(weight,w)):
        if not np.allclose((field*freq.reshape((-1,)+(1,)*(field.ndim-1))).sum(axis=0),
                           base_data.sum(axis=0),rtol=0,atol=1e-13):
            raise ValueError("Lossy compression")
    table(dest/"units.tsv",[dict(endpoint=ep,**r) for r in units])
    table(dest/"proof.tsv",[dict(endpoint=ep,families=len(w),profiles=len(units),policy=sha,
         paired=hashlib.sha256(counts).hexdigest(),weights=hashlib.sha256(w).hexdigest())])
    write(dest/"verified.json",dict(dataset=ds,job=os.environ["SLURM_JOB_ID"],script=digest(__file__),
          compression=digest(ci.__file__),files={k:digest(dest/k) for k in ("units.tsv","proof.tsv")}))


if __name__=="__main__":
    run(sys.argv[1])
