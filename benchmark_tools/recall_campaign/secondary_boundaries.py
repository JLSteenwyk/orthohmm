"""R859: verify encoded material throughout a full production recovery replay."""
from contextlib import ExitStack
import faulthandler
from functools import wraps
import os
import shutil
import sys
from unittest.mock import patch

import numpy as np

from common import HERE,REC,digest,read,task_cpus,write
import emission_pair
from report import table
import score_repeat as repeat
import secondary_matrix as m
from stock_nominations import reduced
from validation_register import records


class Boundaries(m.Monitor):
    def __init__(self,dest,threshold):
        super().__init__(dest,"native",threshold)
        self.vectors = {}
        self.fingerprint = {}
        self.observations = []
        self.chunks = 0
        self.expected = records("R809_blocks",dataset="native")
        self.nominations = records("R809_choices",dataset="native")

    def compare(self,phase):
        if not self.vectors:
            return
        fp = repeat.sums(self.vectors)
        changed = repeat.disagreement(self.fingerprint,fp)
        row = dict(phase=phase,taxa=len(self.seeds),blocks=len(self.blocks),
                   slices=self.chunks,**fp,affected=",".join(changed) or "none")
        self.observations.append(row)
        if changed:
            print("integrity",row,flush=True)
            table(self.dest/"boundaries.tsv",self.observations)
            for k in changed:
                np.save(self.dest/(k+".npy"),self.vectors[k])
            raise ValueError("Input representation changed")

    def select(self,query,target,threads,*,reduced_codes):
        if not self.vectors:
            self.vectors = dict(full=query.flat_sequences,classes=reduced_codes)
            if reduced(query.flat_sequences)!=bytes(reduced_codes):
                raise ValueError("Different initial encoding")
            self.fingerprint = repeat.sums(self.vectors)
        if reduced_codes is not self.vectors["classes"] or query.flat_sequences is not self.vectors["full"]:
            raise ValueError("Query identity changed")
        self.compare("before_nomination")
        result = super().select(query,target,threads,reduced_codes=reduced_codes)
        self.compare("after_nomination")
        a = self.nominations[len(self.seeds)-1]
        if any(str(v)!=a[k] for k,v in self.seeds[-1].items()):
            table(self.dest/"choices.tsv",self.seeds)
            np.save(self.dest/"nomination.npy",result)
            raise ValueError("Different nomination than R809")
        return result

    def bracket(self,fn,name):
        @wraps(fn)
        def monitor(*args,**kwargs):
            if not self.vectors:
                return fn(*args,**kwargs)
            self.compare("before_"+name)
            result = fn(*args,**kwargs)
            self.compare("after_"+name)
            return result
        return monitor

    def score_block(self,*args,**kwargs):
        self.compare("before_viterbi")
        val = super().score_block(*args,**kwargs)
        self.compare("after_viterbi")
        self.chunks += 1
        return val

    def score(self,q,db,matrix,threads,sizes,pending):
        self.compare("before_score")
        self.raw = []
        result = self.standard(q,db,matrix,threads,sizes,pending)
        self.compare("after_score")
        record = m.check_scores(q,db,pending,result,np.concatenate(self.raw),self.threshold)
        self.raw = []
        n = len(self.blocks)
        observation = dict(block=n,chunks=self.chunks,**record)
        self.blocks.append(observation)
        table(self.dest/"boundaries.tsv",self.observations)
        table(self.dest/"choices.tsv",self.seeds)
        table(self.dest/"blocks.tsv",self.blocks)
        if any(str(v)!=self.expected[n][k] for k,v in observation.items()):
            raise ValueError("Score differs from R809")
        print("verified",n,self.chunks,record["proposals"],flush=True)
        self.chunks = 0
        return result


def run(label):
    faulthandler.enable()
    method = label.split("-")[1]
    if (method not in ("stock","sentinel") or task_cpus()!=4
            or shutil.disk_usage(REC).free<220*2**30 or not m.engine.is_c_available()):
        raise ValueError("Unexpected setting")
    dest = REC/"results"/label
    dest.mkdir()
    pin = read(m.replay.PRIOR/"metrics.json")
    stamp = digest(REC/"results/R708-qfo/verified.json")
    observer = Boundaries(dest,pin["metadata"]["evalue_threshold"])
    meta = dict(dataset=method,job=os.environ["SLURM_JOB_ID"],script=digest(__file__),
                driver=digest(m.replay.__file__),reader=digest(m.__file__),
                prototype=digest(emission_pair.__file__),anchor=stamp,
                blocks=digest(HERE/"R809_blocks.tsv"),choices=digest(HERE/"R809_choices.tsv"))
    write(dest/"start.json",meta)
    clock = {}
    with ExitStack() as stack:
        profile = emission_pair.proposed if method=="sentinel" else m.engine.build_profiles_batch
        for lhs,key,rhs in ((m.secondary,"coherent_targets",observer.select),
                            (m.missing_taxa,"_score",observer.score),
                            (m.engine,"build_profiles_batch",observer.bracket(profile,"profile")),
                            (m.engine,"batch_viterbi_multipair_c",observer.score_block)):
            stack.enter_context(patch.object(lhs,key,rhs))
        for key in ("batch_viterbi_c","batch_viterbi_score"):
            stack.enter_context(patch.object(m.engine,key,side_effect=ValueError("Unexpected fallback")))
        result = m.replay.replay(dest,stamp,clock)
    if (len(observer.blocks)!=5 or len(observer.seeds)!=78 or
            reduced(observer.vectors["full"])!=bytes(observer.vectors["classes"])):
        raise ValueError("Incomplete replay or wrong final encoding")
    table(dest/"checks.tsv",[result])
    write(dest/"verified.json",dict(**meta,clock=clock,
          files={f.name:digest(f) for f in dest.iterdir() if f.is_file()}))


if __name__=="__main__":
    run(sys.argv[1])
