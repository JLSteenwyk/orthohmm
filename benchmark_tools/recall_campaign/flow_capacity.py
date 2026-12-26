"""R218u. Identify capacity before partitioning; report ceilings, not predictions."""
import os
import sys
import numpy as np
from common import REC,digest,read,timed,write
from reference import Dataset
from report import table
from scores import Outcome
from screen_combine import cache


def scopes(pre,can,active,group):
    n=len(pre)
    single=(np.bincount(group)[group]==1)
    lo=np.full(n,n,np.int32)
    hi=np.full(n,-1,np.int32)
    np.minimum.at(lo,group,np.where(active,pre,-1))
    np.maximum.at(hi,group,np.where(active,pre,-1))
    return dict(single=active&single,intact=active&(lo[group]==hi[group]),
                all=active,all_parents=np.bincount(pre)[pre]>1,
                all_isolates=np.bincount(can)[can]==1)


def ceiling(r,before,bits):
    gain=r.positive&~before.pred&r.eligible&bits
    best=Outcome(r,pred=before.pred|gain,fp=before.fp)
    return dict(available=int(gain.sum()),unrecovered=int(best.summary["fn"]),
                max_recall=best.score[1],max_f1=best.score[2],max_gain=best.score[2]-before.score[2])


def run(name,folder):
    folder.mkdir()
    clock={}
    with timed(clock,"input"):
        base=REC/f"results/R001-{name}"
        f=base/"pre_refine.npy"
        if digest(f)!=read(base/"replay.json")["files"][f.name]:
            raise ValueError("Changed Leiden labels")
        pre=np.load(f)
        d=Dataset(name)
        can=d.groups("candidate")
        active=(np.bincount(can)[can]==1)&(np.bincount(pre)[pre]>1)
        old=cache(d,"R135","phy")
        g=old["groups"]
    with timed(clock,"eligibility"):
        domains=scopes(pre,can,active,g)
        output=[]
        for r in d.refs:
            base=Outcome(r,pairs=old["keys"]) if r.qfo else Outcome(r,groups=g)
            x,y=r.x,r.y
            for key,mask in domains.items():
                overlap=mask[x]&mask[y]
                for label,within in (("within",pre[x]==pre[y]),("unconstrained",np.ones(len(x),bool))):
                    for mode,valid in (("both",overlap),("at_least_one",mask[x]|mask[y])):
                        output.append(dict(endpoint=r.name,scope=key,boundary=label,mode=mode,genes=int(mask.sum()),
                                           **ceiling(r,base,within&valid)))
        table(folder/"capacity.tsv",output)
    write(folder/"verified.json",dict(dataset=name,job=os.environ["SLURM_JOB_ID"],clock=clock,source=digest(__file__),
        files={"capacity.tsv":digest(folder/"capacity.tsv")}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
