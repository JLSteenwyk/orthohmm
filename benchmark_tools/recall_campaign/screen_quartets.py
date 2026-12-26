"""R116. Test local alignment and duplication evidence on top of recovered phylogenetic pairs."""
import argparse
import os
import time
import numpy as np

from common import REC,digest,timed,write
from reference import Dataset,contains
from report import table
from screen_combine import cache
from screen_islands import controls
from screen_inparalogs import addition
from scores import Outcome


def support(s,f,m):
    # Pairwise events in independent alignments of the same sequences
    # are correlated; agreement is a stability measure, not replication.
    famsa,mafft=s["famsa"],s["mafft"]
    tree=famsa|mafft
    both=famsa&mafft
    guide=(s["direct"]>0)&(s["diffusion"]>0)
    high=s["high"]
    rb=s["rbh"]
    for tag,use in (("famsa",famsa),("mafft",mafft),("both",both),("agree",both&guide),
                    ("any",tree),("confirm",tree&high),("two_of_three",both|(guide&tree)),
                    ("rb",tree&rb)):
        a,b,c,d,e,k,l=(f if tag=="famsa" else m if tag=="mafft" else
                         np.where(np.array([1,1,1,-1,1,1,1])[:,None]>0,np.minimum(f,m),np.maximum(f,m)))
        for kind,mask in (("all",True),("credible",d<=0.),("clear",d<-.02),("favored",e>=0.),
                ("resolved",e>=.02),("closest",b>=0.),("specific",c>=0.),("above",l>=0.),
                ("balanced",(b>=0.)&(d<=0.)),("unique",(b>.025)&(d<0.)),
                ("no_rival",(d<=0.)&((c>=0.)|(k>=0.))),("recent",(e>=0.)|(k>=.025)),
                ("corroborated",((b>=0.)|rb)&(d<0.)),("best_or_recent",(b>=0.)|((k>.05)&(d<0.))),
                ("structural",((c>=0.)|(b>=0.))&(e>=0.)),
                ("no_cross",(d<-.05)|((e>=0.)&(b>=0.)))):
            yield tag+"_"+kind,use&mask


def screen(d,dest,clock):
    with timed(clock,"load evidence"):
        s=cache(d,"R051","support")
        evidence=[]
        for run in ("R114b","R115b"):
            f=cache(d,run,"evidence")
            if not np.array_equal(f["keys"],s["keys"]):
                raise ValueError("Candidate set mismatch")
            evidence.append(f["values"].T)
        original=controls(d)[-1]["phy"]
        prior=cache(d,"R083","phy")["keys"]
        current=[Outcome(r,pairs=prior) for r in d.refs]
        free=~contains(prior,s["keys"])
    result=[]
    with timed(clock,"score"):
        for name,select in support(s,*evidence):
            t,c=time.monotonic(),time.process_time()
            extra=s["keys"][free&select]
            for r,base,old in zip(d.refs,original,current):
                out=addition(r,old,extra)
                diff=out.change(old)
                result.append(dict(mode="phy",experiment=name,endpoint=r.name,
                    **out.summary,**out.change(base),gain_tp=diff["added_tp"],gain_fp=diff["added_fp"],
                    added=len(extra),wall_s=time.monotonic()-t,cpu_s=time.process_time()-c))
    table(dest/"scores.tsv",result)
    write(dest/"verified.json",dict(dataset=d.name,clock=clock,job=os.environ["SLURM_JOB_ID"],
          code=digest(__file__),source="R114b,R115b,R051,R083",files={p.name:digest(p) for p in dest.iterdir()}))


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
    screen(d,dest,clock)
