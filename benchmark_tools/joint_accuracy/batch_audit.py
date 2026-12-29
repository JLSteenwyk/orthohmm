"""Prove whole-family streaming agrees on every D treatment, including the Viterbi backend."""
import argparse

import numpy as np

import bounded_projection as batched
from common import task_cpus,timed
from joint_evidence import base,code,finish,sources,verify
from report import table
import transfer_predict as transfer


def compare(folder,settings,d,limit):
    choice,model,fields = settings
    whole,measure = transfer.logic.evaluate(d,*settings)
    offset = 0
    codes = d.code()

    def segment(ids,prior,z,p,events):
        nonlocal offset
        window = slice(offset,offset+len(ids))
        for name,expected,actual in (("code",codes,ids),("original",d.called,prior),
            ("evidence",d.z,z),("probability",whole["probability"],p),("events",whole["events"],events)):
            if not np.array_equal(expected[window],actual):
                raise ValueError(f"Different {name} at offset {offset}")
        offset+=len(ids)

    arrays,cost = batched.apply(folder,settings,1,limit,segment)
    if (offset!=len(d.z) or any(not np.array_equal(whole[k],arrays[k]) for k in arrays)
            or any(cost[k]!=v for k,v in measure.items())):
        raise ValueError("Changed treatment")
    return dict(**cost,added=len(arrays["added"]),dropped=len(arrays["dropped"]))


def driver():
    return {**batched.driver(),**code(__file__,transfer,transfer.remote)}


def run(dest,key):
    if key not in transfer.REG.DEV or task_cpus()!=1:
        raise ValueError("D only on one thread")
    root = base()
    src = root/f"J002-{key}"
    folder = root/f"J013b-{key}"
    data = [src,folder]+[root/f"J017-lock-{m}" for m in transfer.REG.MODES]
    initial,source = driver(),sources(data)
    transfer.logic.jr.identities()
    cpus = transfer.logic.jr.cli.sim.pin_cores(1)
    dest.mkdir()
    clock,results = {},[]
    for m in transfer.REG.MODES:
        settings = transfer.frozen.load(root/f"J017-lock-{m}","J017-selection",m)
        if transfer.remote.check(root,key,m)!=folder:
            raise ValueError("Unexpected design")
        prior = verify(root/f"J017-replay-{m}-{key}")
        for v in transfer.REG.VIEWS:
            path = src/f"{v}-{m}-R138"
            if transfer.logic.inputs(path,m)!=prior["observed"][v]:
                raise ValueError("Source changed since replay")
            with timed(clock,v+":"+m):
                d = transfer.remote.design(folder,key,v,m)
                limit = (1109,3001,5813,17001)[int(key[1:])%4]
                outcome = compare(path,settings,d,limit)
                results.append(dict(key=key,mode=m,view=v,limit=limit,**outcome))
    if sources(data)!=source or driver()!=initial:
        raise ValueError("Changed code")
    table(dest/"cases.tsv",results)
    finish(dest,clock,source,initial,cpus=cpus,key=key)


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("output")
    p.add_argument("key",choices=transfer.REG.DEV)
    args = p.parse_args()
    run(base()/args.output,args.key)
