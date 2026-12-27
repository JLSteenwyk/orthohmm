"""R610. One unmodified Seq transfer on YGOB, no label use until projection frozen."""
import os
import sys

import numpy as np

import relay_challenge as stress
import seq_yeast as ye
from common import HERE, REC, digest, equivalent, read, timed, write
from panel import rows
from partial_review import source


def lock():
    record, = rows(HERE/"R608_jobs.tsv")
    folder = REC/"results/R608-dev"
    m = source(folder,record["sha256"])
    rule, = rows(folder/"decision.tsv")
    if (m["code"]!=digest(stress.__file__) or m["parent"]!=stress.lock() or
        rule["advance"]!="True" or rule["rule"]!=stress.rule.CODE):
        raise ValueError("Different transfer policy")
    return record["sha256"]


def run(dest):
    ye.validate()
    stamp = lock()
    dest.mkdir()
    clock = {}
    root = REC/"confirmation/R141-ygob-seq"
    with timed(clock,"control"):
        original = read(ye.PRIOR/"verified.json")
        prior = ye.PRIOR/"overlay/projection.npz"
        if (ye.inputs(root)["dataset"]!="ygob" or original["application"]!=digest(root/"verified.json") or
                original["projection"]["projection"]!=digest(prior)):
            raise ValueError("Changed YGOB inputs")
        ids,sp,g,seq,h,lengths = stress.tr.prior(root,dest/"overlay")
        names = sorted(ids,key=ids.get)
        with np.load(prior) as z:
            if (not equivalent(g,z["control"]) or not equivalent(seq,z["primary"])
                    or len(np.unique(sp))!=16):
                raise ValueError("Different YGOB grouping")
    with timed(clock,"predict"):
        new,cost = stress.rule.predict(root,g,sp,lengths,h,seq,seq)
        np.savez_compressed(dest/"projection.npz",control=g,groups=new,primary=seq)
        frozen = digest(dest/"projection.npz")
    with timed(clock,"evaluate"):
        ye.transfer(names,g,new,root,dest)
    if stamp!=lock() or digest(dest/"projection.npz")!=frozen:
        raise ValueError("Changed transfer")
    write(dest/"verified.json",dict(dataset="ygob",clock=clock,job=os.environ["SLURM_JOB_ID"],
          code=digest(__file__),parent=stamp,policy=stress.rule.CODE,cost=cost,scorer=digest(ye.__file__),
          files={p.name:digest(p) for p in dest.iterdir() if p.is_file()}))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1])
