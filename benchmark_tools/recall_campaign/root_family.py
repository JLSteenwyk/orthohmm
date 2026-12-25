"""R045: only trust alternative pair calls if the whole candidate partition agrees."""
import argparse
import os
import time
import numpy as np

from common import REC,digest,timed,write
from reference import Dataset
from report import table
from screen_combine import cache
from screen_inparalogs import addition
from screen_conflicts import remove
from scores import Outcome


def consistent(candidate,original,other):
    """Detect one-to-many in either direction. Both are refinements of candidate."""
    compatible=np.ones(int(candidate.max())+1,bool)
    def conflicts(x,y):
        a,b=np.unique(x,return_index=True)
        local=np.empty(int(a.max())+1,y.dtype)
        local[a]=y[b]
        disagrees=(local[x]!=y)
        compatible[candidate[disagrees]]=False
    conflicts(original,other)
    conflicts(other,original)
    return compatible


def policies(before,after,can,extra,lost):
    n=len(can)
    agree=consistent(can,before,after)
    size=np.bincount(can)
    one=np.bincount(before)[before]==size[can]
    no_split=np.zeros(len(size),bool)
    no_split[can[one]]=True
    plus=extra["keys"]
    minus=lost["keys"]
    p,q=can[plus//n],can[minus//n]
    if np.any(p!=can[plus%n]) or np.any(q!=can[minus%n]):
        raise ValueError("Inter-candidate prediction")
    gain=np.bincount(p,minlength=len(size))
    removed=np.bincount(q,minlength=len(size))
    ratio=np.minimum(gain,removed)>=.25*np.maximum(gain,removed)
    for word,eligible in (("equal",agree),("intact",agree&no_split),
                         ("more",agree&(gain>=removed)),("comparable",agree&ratio),
                         ("balanced",agree&(gain*2>=removed)),("partial",agree&~no_split)):
        yield word,plus[eligible[p]],minus[eligible[q]]
        yield word+"_add",plus[eligible[p]],minus[:0]
        yield word+"_consensus",plus[eligible[p]&extra["conserved"]],minus[eligible[q]&~lost["conserved"]]


def run(d,dest,clock):
    with timed(clock,"data"):
        can=d.groups("candidate")
        base=cache(d,"R033c","control")
        before=[Outcome(r,pairs=base["keys"]) for r in d.refs]
        rows=[]
    for mode in ("midpoint","min_variance"):
        with timed(clock,mode):
            altered=cache(d,"R033c",mode)
            extra=cache(d,"R044",mode+"_extra")
            lost=cache(d,"R044",mode+"_lost")
            for label,plus,drop in policies(base["groups"],altered["groups"],can,extra,lost):
                t,c=time.monotonic(),time.process_time()
                records=[]
                for r,origin in zip(d.refs,before):
                    after=addition(r,remove(r,origin,drop),plus)
                    change=after.change(origin)
                    records.append(tuple(change[k] for k in ("added_tp","added_fp","lost_tp","removed_fp")))
                    rows.append(dict(experiment=mode+":"+label,mode="phy",endpoint=r.name,
                                 **after.summary,**change,added=len(plus),removed=len(drop),
                                 wall_s=time.monotonic()-t,cpu_s=time.process_time()-c))
                print(mode,label,records,flush=True)
    table(dest/"scores.tsv",rows)
    write(dest/"verified.json",dict(job=os.environ["SLURM_JOB_ID"],dataset=d.name,clock=clock,
          code=digest(__file__),files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("run")
    args=p.parse_args()
    dest=REC/f"results/{args.run}"
    dest.mkdir(parents=True)
    clock={}
    with timed(clock,"inputs"):
        d=Dataset("qfo")
    run(d,dest,clock)
