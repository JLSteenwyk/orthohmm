"""R849. Check live normalization factors at individual computational boundaries."""
from contextlib import ExitStack
from functools import wraps
import os
import sys
from unittest.mock import patch

import numpy as np

from common import HERE,REC,digest,write
from report import table
import layout_watch as w
from validation_register import records


def audit(x,base):
    return int(np.count_nonzero(x!=base))


class Stages(w.Probe):
    def __init__(self,*args):
        super().__init__(*args)
        self.rows = []
        self.part = -1

    def witness(self,stage,name):
        changed = audit(self.scale,self.reference)
        self.rows.append(dict(start=self.index,chunk=self.part,stage=stage,boundary=name,
                              tests=len(self.scale),diff=changed))
        if changed:
            print(self.rows[-1],flush=True)
            table(self.folder/"steps.tsv",self.rows)
            self.save()

    def save(self):
        x = np.flatnonzero(self.scale!=self.reference)
        np.savez(self.folder/f"changed-{self.index}-{self.part}-{len(self.rows)}.npz",
                 indices=x,observed=self.scale[x],expected=self.reference[x])
        if sum(r["diff"]>0 for r in self.rows)>12:
            raise ValueError("Stop on repeated differences")
        self.scale[x] = self.reference[x]

    def monitor(self,original,label):
        @wraps(original)
        def track(*args,**kwargs):
            if label=="block":
                self.part += 1
            self.witness(label,"before")
            val = original(*args,**kwargs)
            self.witness(label,"after")
            return val
        return track

    def invoke(self,q,db,matrix,threads,sizes,pending):
        engine = w.work.engine
        block, = records("R846_checks",layout=self.layout,start=str(self.index))
        r,c = np.nonzero(pending>=0)
        def scale():
            return np.sqrt(q.lengths[r].astype(float)*db.lengths[pending[r,c]])
        off = self.index
        self.part = -1
        self.scale = scale()
        fingerprint = w.work.parity.sha(self.scale)
        # Use the read-only baseline separately from the candidate observation.
        self.reference = np.frombuffer(self.scale.tobytes(),dtype=self.scale.dtype)
        if fingerprint!=block["scale"]:
            raise ValueError("Input baseline mismatch")
        probes = dict(_score_block="block",build_profiles_batch="profile",
                      batch_viterbi_multipair_c="viterbi",multiple_database_evalues="evalues")
        with ExitStack() as stack:
            for key,label in probes.items():
                stack.enter_context(patch.object(engine,key,self.monitor(getattr(engine,key),label)))
            result = self.score(q,db,matrix,threads,sizes,pending)
        self.witness("score","return")
        after = scale()
        if w.work.parity.sha(self.reference)!=fingerprint:
            raise ValueError("Comparator differs from R846")
        self.state = (off,self.scale,after,fingerprint,block)
        self.index += pending.shape[1]
        table(self.folder/"steps.tsv",self.rows)
        print("audited",off,self.part+1,len(self.rows),flush=True)
        return result


def run(label):
    dest = REC/"results"/label
    probe = Stages(dest,label.split("-")[1])
    original = w.work.write
    def ticket(path,data):
        failed = any(r["diff"] for r in probe.rows)
        if path.name=="verified.json" and failed:
            print("Stage discrepancy; observation only",flush=True)
        original(path,dict(data,observer=digest(__file__),probe=digest(w.__file__),
                           observed_change=failed,prerequisite=digest(HERE/"R846_checks.tsv")))
    with patch.object(w.work.mt,"_score",probe.invoke),patch.object(w.work,"compare",probe.finish), \
            patch.object(w.work,"write",ticket):
        w.work.run(label)
    if probe.index!=78:
        raise ValueError("Incomplete observer")


if __name__=="__main__":
    run(sys.argv[1])
