"""R017: trial search unions and graph settings; never score candidate closure as native pairs."""
import argparse
from dataclasses import dataclass
import os
from pathlib import Path
import sys

import numpy as np

from common import BUILD,REC,digest,read,timed,write
# Spawned profile workers inherit the parent's path but not its modules.
# Bind the frozen build before importing any legacy scoring helpers.
sys.path.insert(0,str(BUILD))
from replay import replay
from report import table


@dataclass
class Trial:
    dataset:str
    extra:int=0
    resolution:float=.1
    factor:float=1.
    alternate:str="R011"
    channel:str="all"

    def hits(self,q,t,s,sp,provenance):
        if not self.extra:
            return q,t,s
        root=REC/f"results/{self.alternate}-{self.dataset}"
        sha=digest(root/"novel.npz")
        if read(root/"verified.json")["files"]["novel.npz"]!=sha:
            raise ValueError("Unverified hits")
        provenance["novel"]=sha
        v=np.load(root/"novel.npz")
        use=v["rank"]<=self.extra
        if self.channel=="cross":
            use&=sp[v["x"]]!=sp[v["y"]]
        elif self.channel=="coherent":
            use&=v["support"][:,2]>=3
        elif self.channel!="all":
            raise ValueError(self.channel)
        return tuple(np.concatenate([source,v[name][use]]) for source,name in zip((q,t,s),("x","y","score")))


def assess(d,source,dest,clock,experiment):
    from scores import Outcome, group_stats
    from screen_islands import controls
    pre,seq,can,phy,before=controls(d)
    stages,rows=[],[]
    for stage in ("pre_refine","seq","candidate"):
        groups=np.load(source/f"{stage}.npy")
        baseline={"pre_refine":pre,"seq":seq,"candidate":can}[stage]
        if experiment=="control" and not np.array_equal(groups,baseline):
            raise AssertionError("Control partition mismatch")
        stats=group_stats(groups,d.sp)
        for r,original in zip(d.refs,before["seq"]):
            if stage!="seq":
                original=Outcome(r,groups=baseline)
            after=Outcome(r,groups=groups)
            row=dict(experiment=experiment,mode="seq" if stage=="seq" else stage,
                     endpoint=r.name,**after.summary,**after.change(original),**stats)
            stages.append(row)
            if stage=="seq":
                rows.append(row)
            print(stage,r.name,after.score,flush=True)
    table(dest/"scores.tsv",rows)
    table(dest/"diagnostic.tsv",stages)
    write(dest/"verified.json",dict(dataset=d.name,job=os.environ["SLURM_JOB_ID"],clock=clock,
        script=digest(__file__),replay=digest(source/"replay.json"),
        files={p.name:digest(p) for p in dest.iterdir() if p.is_file()}))


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dataset")
    parser.add_argument("run")
    parser.add_argument("experiment")
    parser.add_argument("--extra",type=int,default=0)
    parser.add_argument("--resolution",type=float,default=.1)
    parser.add_argument("--factor",type=float,default=1.)
    parser.add_argument("--alternate",default="R011")
    parser.add_argument("--channel",default="all")
    args=parser.parse_args()
    dest=REC/f"results/{args.run}"
    clock={}
    trial=Trial(**{k:getattr(args,k) for k in Trial.__annotations__})
    with timed(clock,"replay"):
        replay(args.dataset,dest,trial)
    with timed(clock,"data"):
        from reference import Dataset
        d=Dataset(args.dataset)
    assess(d,dest,dest,clock,args.experiment)
