"""Native QfO pair-only screen, no changes to orthogroup co-membership."""
import argparse
import os

import numpy as np

from common import REC,digest,timed,write
from inparalogs import prepare_features,variants
from reference import Dataset
from report import table
from scores import Outcome
from screen_bridge import get_hits
from stages import checked


def addition(r,before,keys):
    extra=Outcome(r,pairs=keys)
    if extra.fp&before.fp or np.any(extra.tp&before.tp):
        raise ValueError("Addition overlaps previous calls")
    return Outcome(r,pred=before.pred|extra.pred,fp=before.fp|extra.fp)


def screen(d,dest,clock):
    with timed(clock,"control"):
        tree=checked(REC/"results/R004-qfo","layers.npz","sha")
        native=tree["keys"][tree["retained"]]
        assign=d.groups("phy")
        keys=tree["keys"]
        include=((tree["codes"]==3)|(tree["codes"]==4))&(assign[keys//d.n]==assign[keys%d.n])
        keys=keys[include]
        low=tree["codes"][include]==3
        del tree
        before=[Outcome(r,pairs=native) for r in d.refs]
    with timed(clock,"support"):
        print(len(keys),int(low.sum()))
        data=prepare_features(keys,native,d.sp,get_hits(d))
        np.savez(dest/"evidence.npz",keys=keys,low=low,**data)
    with timed(clock,"rules"):
        rows=[]
        for rule,mask in variants(data,low):
            result=[]
            extra=keys[mask]
            for r,base in zip(d.refs,before):
                after=addition(r,base,extra)
                if rule=="weak_mutual":
                    check=Outcome(r,pairs=np.union1d(native,extra))
                    assert check.fp==after.fp and np.array_equal(check.pred,after.pred)
                diff=after.change(base)
                result.append((diff["added_tp"],diff["added_fp"]))
                rows.append(dict(experiment=rule,mode="phy",endpoint=r.name,**after.summary,**diff,added=len(extra)))
            print(rule,len(extra),result,flush=True)
        table(dest/"scores.tsv",rows)
    write(dest/"verified.json",dict(dataset=d.name,job=os.environ["SLURM_JOB_ID"],clock=clock,
        script=digest(__file__),files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run")
    args=parser.parse_args()
    clock={}
    dest=REC/f"results/{args.run}"
    dest.mkdir(parents=True)
    with timed(clock,"data"):
        d=Dataset("qfo")
    screen(d,dest,clock)
