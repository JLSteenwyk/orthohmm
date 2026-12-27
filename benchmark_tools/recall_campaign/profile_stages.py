"""R853. Orthogonal verification of profile construction and score calculation."""
from contextlib import ExitStack
from functools import wraps
import sys
from unittest.mock import patch

import numpy as np

import score_repeat as repeat
from common import REC,digest,task_cpus,write
from report import table


class BlockCheck:
    def __init__(self, arrays, directory, archived, scorer):
        self.arrays,self.directory,self.archived,self.scorer = arrays,directory,archived,scorer
        self.initial = repeat.sums(arrays)
        self.rows = []
        self.stage = None
        self.reset(0)

    def reset(self,seq):
        self.seq = seq
        self.part = -1
        self.cursor = 0

    def observe(self,label,point):
        data = repeat.sums(self.arrays)
        diff = repeat.disagreement(self.initial,data)
        self.rows.append(dict(repeat=self.seq,part=self.part,phase=label,point=point,**data))
        if diff:
            print("changed",self.rows[-1],diff,flush=True)
            table(self.directory/"stages.tsv",self.rows)
            write(self.directory/"event.json",dict(repeat=self.seq,part=self.part,
                  phase=label,point=point,diff=diff,original=self.initial,current=data))
            for name in diff:
                np.save(self.directory/(name+".npy"),self.arrays[name])
            raise ValueError("Independent reference changed")

    def monitor(self,fn,name):
        @wraps(fn)
        def invoke(*args,**kwargs):
            if name=="block":
                self.part += 1
                print("block",self.seq,self.part,flush=True)
            self.observe(name,"begin")
            val = fn(*args,**kwargs)
            self.observe(name,"end")
            return val
        return invoke

    def score(self,*args,**kwargs):
        end = self.cursor+len(args[8])
        if self.archived:
            result = self.arrays["expected"][self.cursor:end].copy()
        else:
            result = self.scorer(*args,**kwargs)
        self.cursor = end
        return result


def run(label):
    tag = label.split("-")[1]
    archived = tag=="archived"
    threads = task_cpus()
    if threads!=(1 if archived else 4):
        raise ValueError("Wrong CPU count")
    dest = REC/"results"/label
    dest.mkdir()
    mode = "release" if archived else tag
    kernel,conf = repeat.configure(mode,dest)
    meta = dict(dataset=tag,job=repeat.os.environ["SLURM_JOB_ID"],script=digest(__file__),
                reader=digest(repeat.__file__),numpy=np.__version__,archived=archived,
                threads=threads,**conf)
    write(dest/"start.json",meta)
    model = repeat.layout.parity.canonical(repeat.layout.parity.design.Dataset("qfo"))
    data = repeat.inputs(model)
    engine = repeat.layout.engine
    probe = BlockCheck(data[-1],dest,archived,engine.batch_viterbi_multipair_c)
    outputs = []
    with ExitStack() as stack:
        stack.enter_context(patch.object(repeat.viterbi,"_c_hmm_lib",kernel))
        for module,name,key in ((engine,"_score_block","block"),(engine,"build_profiles_batch","profile"),
                                (np,"take","take")):
            stack.enter_context(patch.object(module,name,probe.monitor(getattr(module,name),key)))
        stack.enter_context(patch.object(engine,"batch_viterbi_multipair_c",probe.monitor(probe.score,"score")))
        for seq in range(3):
            probe.reset(seq)
            steps,row = repeat.trial(seq,data,threads,dest)
            if probe.cursor!=len(probe.arrays["expected"]) or probe.part+1!=len(steps):
                raise ValueError("Missing score block")
            outputs.append(row)
            table(dest/"summary.tsv",outputs)
            table(dest/"stages.tsv",probe.rows)
    write(dest/"verified.json",dict(**meta,anchor=model["native"],matrix=model["primary"],
          files={p.name:digest(p) for p in dest.iterdir() if p.suffix!=".so"}))


if __name__=="__main__":
    run(sys.argv[1])
