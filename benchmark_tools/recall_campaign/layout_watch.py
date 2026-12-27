"""R847: bracket score calculation with archived, input-only normalization checks."""
from pathlib import Path
import sys
from unittest.mock import patch
import numpy as np

import secondary_layout as work
from common import HERE, REC, digest, read
from validation_register import records


def agreement(scale,norm,reference):
    raw = np.rint(norm*scale).astype(np.int32)
    observed = dict(scale=work.parity.sha(scale),norm=work.parity.sha(norm),raw=work.parity.sha(raw))
    discrepancy = raw/scale!=norm
    return dict(hashes=observed,absent=[k for k,v in observed.items() if v!=reference[k]],
                invalid=int(discrepancy.sum()))


class Probe:
    def __init__(self,folder,layout):
        self.folder = folder
        self.layout = layout
        self.index = 0
        self.score = work.mt._score
        self.compare = work.compare

    def invoke(self,q,db,matrix,threads,sizes,pending):
        block, = records("R846_checks",layout=self.layout,start=str(self.index))
        r,c = np.nonzero(pending>=0)
        def scale():
            return np.sqrt(q.lengths[r].astype(float)*db.lengths[pending[r,c]])
        off = self.index
        self.index += pending.shape[1]
        before = scale()
        fingerprint = work.parity.sha(before)
        print("begin",off,fingerprint,block["scale"],flush=True)
        result = self.score(q,db,matrix,threads,sizes,pending)
        after = scale()
        self.state = (off,before,after,fingerprint,block)
        return result

    def finish(self,pending,ref,ids,result,raw):
        row,r,c,bad = self.compare(pending,ref,ids,result,raw)
        offset,before,after,fingerprint,block = self.state
        norm = ref[1][r,c]
        comparison = dict(before=agreement(before,norm,block),after=agreement(after,norm,block),
                          measured=agreement(after,result.scores,block),anchor=block["raw"],
                          observed=work.parity.sha(raw),initial=fingerprint,**row)
        work.write(self.folder/f"pass-{offset}.json",comparison)
        suspect = bad|(before!=after)|(np.rint(norm*after)/after!=norm)|(raw/after!=result.scores)
        if (suspect.any() or any(v["absent"] or v["invalid"] for v in
                (comparison[k] for k in ("before","after","measured"))) or fingerprint!=block["scale"]
                or comparison["observed"]!=block["raw"]):
            np.savez(self.folder/f"deviation-{offset}.npz",r=r,c=c,scale=after,prior=before,
                     norm=norm,scored=result.scores,raw=raw,suspect=suspect)
            raise ValueError("Discrepancies preserved")
        print("end",offset,len(norm),comparison["observed"],flush=True)
        return row,r,c,bad


def run(label):
    dest = REC/"results"/label
    probe = Probe(dest,label.split("-")[1])
    driver = work.run
    def ticket(path,data):
        if Path(path).name=="verified.json":
            data = dict(data,observer=digest(__file__),prerequisite=digest(HERE/"R846_checks.tsv"))
        return original(path,data)
    original = work.write
    with patch.object(work.mt,"_score",probe.invoke),patch.object(work,"compare",probe.finish), \
            patch.object(work,"write",ticket):
        driver(label)
    if probe.index!=78 or read(dest/"verified.json")["observer"]!=digest(__file__):
        raise ValueError("Incomplete observer")


if __name__=="__main__":
    run(sys.argv[1])
