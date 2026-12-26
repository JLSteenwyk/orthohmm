"""R056. Change the entire tree only on defined gene duplication evidence."""
import argparse
import time
import os

import numpy as np

from common import REC,digest,timed,write
from reference import Dataset
from report import table
from root_family import consistent
from root_decisions import shifts
from screen_combine import cache
from screen_conflicts import remove
from screen_inparalogs import addition
from scores import Outcome


def depth(candidate,groups,sp):
    """Count taxa contributing copies to different root groups, not just copies."""
    _,labels=np.unique(groups,return_inverse=True)
    count=len(np.unique(labels))
    original=np.full(count,-1,np.int32)
    original[labels]=candidate
    if not np.array_equal(original[labels],candidate):
        raise ValueError("Incoherent candidate ancestry")
    n=int(candidate.max())+1
    width=int(sp.max())+1
    parents=labels.astype(np.int64)*width+sp
    unique=np.unique(parents)
    taxon=original[unique//width].astype(np.int64)*width+unique%width
    ids,copies=np.unique(taxon,return_counts=True)
    shared=np.bincount(ids[copies>1]//width,minlength=n)
    span=np.bincount(ids//width,minlength=n)
    blocks=np.bincount(original,minlength=n)
    return shared,span,blocks


def mechanisms(can,sp,base,alt,second):
    x,span,n=depth(can,base,sp)
    y,_,m=depth(can,alt,sp)
    equal=consistent(can,base,alt)
    agree=consistent(can,alt,second)
    split=(n==1)&(m>1)
    keep=(n>1)&(m==1)
    yield "same",equal
    yield "same_shared",equal&agree
    yield "unchanged",np.zeros(len(n),bool)
    for label,use in (("any",np.ones(len(m),bool)),("corroborated",agree)):
        for count in (1,2,3,4,6,8):
            alternative=split&(y>=count)
            restore=keep&(x<count)
            for key,mask in (("split",alternative),("restore",restore),
                              ("both",alternative|restore)):
                yield "%s_%s_%d"%(label,key,count),use&mask
        for fraction in (.15,.25,.50,.75):
            alternative=split&(y>=2)&(y>=fraction*span)
            restore=keep&(x<fraction*span)
            for key,mask in (("split",alternative),("restore",restore),
                             ("both",alternative|restore)):
                yield "%s_%s_f%d"%(label,key,round(100*fraction)),use&mask


def run(d,dest,clock):
    with timed(clock,"load"):
        can=d.groups("candidate")
        base=cache(d,"R033c","control")
        roots={k:cache(d,"R033c",k) for k in ("midpoint","min_variance")}
        original=[Outcome(r,**({"pairs":base["keys"]} if r.qfo else {"groups":base["groups"]}))
                  for r in d.refs]
    rows=[]
    for mode,alt in roots.items():
        other=roots["midpoint" if mode=="min_variance" else "min_variance"]
        with timed(clock,mode+"_prepare"):
            extra=shifts(alt,base,d.n,other)["keys"]
            missing=shifts(base,alt,d.n,other)["keys"]
            p=can[extra//d.n]
            q=can[missing//d.n]
            rules=dict(mechanisms(can,d.sp,base["groups"],alt["groups"],other["groups"]))
            np.savez(dest/(mode+".npz"),**rules)
        with timed(clock,mode+"_score"):
            for policy,eligible in rules.items():
                t,c=time.monotonic(),time.process_time()
                gain=extra[eligible[p]]
                loss=missing[eligible[q]]
                groups=np.where(eligible[can],alt["groups"],base["groups"])
                results=[]
                for r,b in zip(d.refs,original):
                    if r.qfo:
                        after=addition(r,remove(r,b,loss),gain)
                    else:
                        after=Outcome(r,groups=groups)
                    delta=after.change(b)
                    results.append(tuple(delta[k] for k in ("added_tp","added_fp","lost_tp","removed_fp")))
                    rows.append(dict(experiment=mode+":"+policy,mode="phy",endpoint=r.name,
                                     **after.summary,**delta,added=len(gain),removed=len(loss),
                                     wall_s=time.monotonic()-t,cpu_s=time.process_time()-c))
                print(mode,policy,results,flush=True)
    table(dest/"scores.tsv",rows)
    write(dest/"verified.json",dict(job=os.environ["SLURM_JOB_ID"],dataset=d.name,clock=clock,
          code=digest(__file__),files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("dataset")
    p.add_argument("run")
    args=p.parse_args()
    dest=REC/f"results/{args.run}"
    dest.mkdir(parents=True)
    clock={}
    with timed(clock,"dataset"):
        d=Dataset(args.dataset)
    run(d,dest,clock)
