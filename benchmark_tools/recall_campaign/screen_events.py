"""R123. Assess gene-tree alternatives on the actual guarded-root topology."""
import argparse
import os
import time
import numpy as np
import orthohmm.orthohmm
import leidenalg._c_leiden
from common import REC,digest,timed,write
from reference import Dataset
from screen_combine import cache
from screen_islands import controls
from screen_inparalogs import addition
from report import table
from scores import Outcome
from screen_bridge import get_hits
from screen_sparse import read_extra
from orthohmm import recovery_evidence as ev
from numba import njit


@njit(cache=True)
def confirm(keys,sp,h):
    n=len(sp)
    vote=np.zeros(len(keys),np.int8)
    other=np.zeros(len(keys),np.int8)
    for i,key in enumerate(keys):
        x,y=key//n,key%n
        for a,b in ((x,y),(y,x)):
            pos=ev._find(sp,h,a,sp[b])
            if pos>=0:
                if h.target[pos]==b:
                    vote[i]+=1
                elif h.runner_up[pos]<.85*h.score[pos]:
                    other[i]+=1
    return vote,other


def choices(q,events,vote,other):
    hit,margin,peer,cross,direct,recent,both=q.T
    nonshared=events["shadow"]==0
    uncertain=events["codes"]==3
    single=events["copies"]==1
    rare=events["copies"]*5<=events["taxa"]
    unmapped=~events["mapping"]
    weak=(events["support"]>=0)&(events["support"]<.9)
    clear=(margin>0)&(cross<=0.)
    for name,mask in (("weak",uncertain),("one",single),("sparse",rare),
                      ("branch",single&weak),("few",single&rare),
                      ("isolated",uncertain&nonshared),("other",single&nonshared),
                      ("exposed",rare&nonshared)):
        for policy,use in (("identity",clear),("margin",clear&(margin>.025)),
                           ("peer",clear&(peer>0)),("unique",clear&(direct>0)),
                           ("hmm",clear&(vote>0)),("no_rival",clear&(other==0)),
                           ("dual",clear&(vote==2)),("unanimous",(vote==2)&(cross<=0.)),
                           ("topology",(direct>.025)&(other==0)),
                           ("competitor",clear&(other==0)&(peer>0))):
            yield name+"_"+policy,mask&use


def run(d,dest,clock):
    with timed(clock,"load evidence"):
        tree=cache(d,"R122","events")
        align=cache(d,"R119","evidence")
        if not np.array_equal(tree["keys"],align["keys"]):
            raise ValueError("Alignment index mismatch")
        take=~align["selected"]
        keys=tree["keys"][take]
        data={k:v[take] for k,v in tree.items()}
        prior=cache(d,"R083","phy")["keys"]
        old=[Outcome(r,pairs=prior) for r in d.refs]
        original=controls(d)[-1]["phy"]
        extra=read_extra(d,"R053")
        h=ev.leaders(d.sp,get_hits(d),tuple(extra[k] for k in ("x","y","score")))
        vote,other=confirm(keys,d.sp,h)
        np.savez(dest/"votes.npz",keys=keys,vote=vote,other=other)
    records=[]
    with timed(clock,"screen"):
        for name,select in choices(align["values"][take],data,vote,other):
            t,cpu=time.monotonic(),time.process_time()
            additional=keys[select]
            for r,b,o in zip(d.refs,original,old):
                after=addition(r,o,additional)
                step=after.change(o)
                records.append(dict(mode="phy",experiment=name,endpoint=r.name,**after.summary,
                    **after.change(b),affected=len(additional),gain_tp=step["added_tp"],gain_fp=step["added_fp"],
                    wall_s=time.monotonic()-t,cpu_s=time.process_time()-cpu))
    table(dest/"scores.tsv",records)
    write(dest/"verified.json",dict(dataset=d.name,clock=clock,job=os.environ["SLURM_JOB_ID"],
          code=digest(__file__),source="R122,R119,R083,R053",files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("dataset")
    p.add_argument("run")
    args=p.parse_args()
    dest=REC/f"results/{args.run}"
    dest.mkdir(parents=True)
    clock={}
    with timed(clock,"setup"):
        d=Dataset(args.dataset)
    run(d,dest,clock)
