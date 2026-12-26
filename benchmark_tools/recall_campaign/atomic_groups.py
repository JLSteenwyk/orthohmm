"""R239. Finest disjoint partition consistent with all (or selected) prior pairs."""
import os
import sys
import numpy as np

from flow_score import corroborate,rec,validate
from common import REC,write,digest,timed
from intact_limits import identify,price
from join_support import components
from reference import Dataset
from report import table
from scores import Outcome
from screen_combine import cache


def split(g,keys,keep):
    n=len(g)
    x,y=np.divmod(keys,n)
    if np.any(g[x]!=g[y]):
        raise ValueError("Native cross-boundary pair")
    labels=components(n,x,y,keep)
    if np.any(g[labels]!=g) or np.any(labels[x[keep]]!=labels[y[keep]]):
        raise ValueError("Incorrect component labeling")
    return labels,labels[x]==labels[y]


def audit(ref,base,g,keys,new,still):
    # Attribute a positive to its finest atomic components, not a proposed reassignment.
    eligible=ref.positive&ref.eligible&~base.pred&(g[ref.x]!=g[ref.y])
    edge=identify(new,ref.x[eligible],ref.y[eligible])
    codes,index,counts=np.unique(edge,return_inverse=True,return_counts=True)
    err,_=price(ref,new,codes,counts)
    available=eligible.copy()
    available[eligible]=err[index]==0
    upper=Outcome(ref,pred=base.pred|available,fp=base.fp)
    # A stand-alone split cannot preserve all group endpoints just because it preserves pairs.
    after=Outcome(ref,pairs=keys[still]) if ref.qfo else Outcome(ref,groups=new)
    z=after.change(base)
    return dict(endpoint=ref.name,prior_tp=base.summary["tp"],prior_fp=base.summary["fp"],
             orphan_tp=z["lost_tp"],removed_fp=z["removed_fp"],
             split_p=after.score[0],split_r=after.score[1],split_f=after.score[2],
             dp=z["delta_precision"],dr=z["delta_recall"],df=z["delta_f1"],
             opportunity=int(eligible.sum()),clean_possible=int(available.sum()),
             optimistic_added_f=upper.score[2]-base.score[2])


def run(d,dest):
    validate()
    dest.mkdir()
    clock={}
    with timed(clock,"input"):
        src=cache(d,"R135","phy")
        g,keys=src["groups"],src["keys"]
        prior=cache(d,"R201","prior")
        h=rec.Leaders(*(prior[k] for k in ("offset","target","score","runner")))
        base=[Outcome(r,pairs=keys) if r.qfo else Outcome(r,groups=g) for r in d.refs]
    with timed(clock,"support"):
        gap=corroborate(d.sp,h,keys)
        mn,mx=gap.min(axis=1),gap.max(axis=1)
        del gap
    rows=[]
    sizes=[]
    for tag,use in (("native",np.ones(len(keys),bool)),("leader",mx>0),("decisive",mx>=.15),
                    ("mutual",mn>0),("decisive_mutual",mn>=.15)):
        with timed(clock,tag):
            new,still=split(g,keys,use)
            n=np.bincount(g)
            count=np.bincount(new)
            fragments=np.bincount(g[np.flatnonzero(count)])
            sizes.append(dict(scope=tag,roots=int((n>0).sum()),components=int((count>0).sum()),
                  split=int((fragments>1).sum()),new_singletons=int((count==1).sum()-(n==1).sum()),
                  total_pairs=len(keys),evidence=int(use.sum()),crossing=int((~still).sum())))
            for ref,before in zip(d.refs,base):
                rows.append(dict(scope=tag,**audit(ref,before,g,keys,new,still)))
    table(dest/"pressure.tsv",rows)
    table(dest/"components.tsv",sizes)
    write(dest/"verified.json",dict(dataset=d.name,job=os.environ["SLURM_JOB_ID"],clock=clock,
            code=digest(__file__),files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(Dataset(sys.argv[1]),REC/"results"/sys.argv[2])
