"""R851: per-stage immutable fingerprints, without holding a second live factor vector."""
from contextlib import ExitStack
import sys
from unittest.mock import patch

import numpy as np

import layout_stages as stages
import layout_watch as w
from common import HERE, REC, digest
from report import table
from validation_register import records


class DigestProbe(stages.Stages):
    def witness(self,stage,name):
        value = w.work.parity.sha(self.scale)
        self.rows.append(dict(start=self.index,chunk=self.part,stage=stage,boundary=name,
                              tests=len(self.scale),fingerprint=value,match=int(value==self.fingerprint)))
        if value!=self.fingerprint:
            table(self.folder/"steps.tsv",self.rows)
            print(self.rows[-1],flush=True)
            fresh = self.rebuild()
            wrong = self.scale!=fresh
            np.savez(self.folder/"differences.npz",observed=self.scale[wrong],expected=fresh[wrong],
                     changed=np.flatnonzero(wrong),reconstructed=w.work.parity.sha(fresh))
            raise ValueError("Stop on first changed fingerprint")

    def invoke(self,q,db,matrix,threads,sizes,pending):
        engine = w.work.engine
        block, = records("R846_checks",layout=self.layout,start=str(self.index))
        r,c = np.nonzero(pending>=0)
        def scale():
            return np.sqrt(q.lengths[r].astype(float)*db.lengths[pending[r,c]])
        self.part = -1
        self.scale = scale()
        self.rebuild = scale
        self.fingerprint = block["scale"]
        self.witness("start","initial")
        probes = dict(_score_block="block",build_profiles_batch="profile",
                      batch_viterbi_multipair_c="viterbi",multiple_database_evalues="evalues")
        with ExitStack() as stack:
            for key,label in probes.items():
                stack.enter_context(patch.object(engine,key,self.monitor(getattr(engine,key),label)))
            result = self.score(q,db,matrix,threads,sizes,pending)
        self.witness("score","return")
        self.state = (self.index,self.scale,scale(),self.fingerprint,block)
        self.rebuild = None
        self.index += pending.shape[1]
        table(self.folder/"steps.tsv",self.rows)
        return result

    def finish(self,*args):
        result = super().finish(*args)
        self.scale = self.state = None
        return result


def run(label):
    dest = REC/"results"/label
    probe = DigestProbe(dest,label.split("-")[1])
    original = w.work.write
    def ticket(path,data):
        if path.name=="verified.json":
            data.update(observer=digest(__file__),probe=digest(w.__file__),stages=digest(stages.__file__),
                        prerequisite=digest(HERE/"R846_checks.tsv"))
        original(path,data)
    with patch.object(w.work.mt,"_score",probe.invoke),patch.object(w.work,"compare",probe.finish), \
            patch.object(w.work,"write",ticket):
        w.work.run(label)
    if probe.index!=78:
        raise ValueError("Incomplete observer")


if __name__=="__main__":
    run(sys.argv[1])
