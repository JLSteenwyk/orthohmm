"""R121. Identify disjoint, in-clade, nested and deep-overlap false negatives after recovery."""
import argparse
import os
import numpy as np
from common import REC,timed,digest,write
from reference import Dataset
from screen_graft import mapping,locations
from screen_islands import controls
from screen_combine import cache
from scope import composition
from scores import Outcome
from report import table


def distinguish(r,hit,pre,seq,can,phy,g,sp,lca,loc,mask,ev):
    active=r.positive & ~hit.tp
    x,y=r.x,r.y
    a,b=g[x],g[y]
    shared=mask[a]&mask[b]
    both=shared.any(axis=1)
    contained=np.all(shared==mask[a],axis=1)|np.all(shared==mask[b],axis=1)
    la,lb=loc[a],loc[b]
    root=len(lca)-1
    same=la==lb
    a_nested=(lca[la,lb]==lb)&~same
    b_nested=(lca[la,lb]==la)&~same
    outgroup=(a_nested&(lca[la,sp[y]]!=la))|(b_nested&(lca[lb,sp[x]]!=lb))
    free=((np.bincount(seq)[seq]==1)&(np.bincount(pre)[pre]>1))
    unavailable=np.bincount(g[free|(np.bincount(phy)[phy]!=np.bincount(can)[can])],minlength=len(mask))>0
    tests=[
        ("ineligible",~r.eligible),("same_root",a==b),("same_candidate",can[x]==can[y]),
        ("shattered",pre[x]==pre[y]),("disjoint",~both),("other_split",unavailable[a]|unavailable[b]),
        ("inside_root",lca[la,lb]!=root),("nested_outgroup",outgroup),
        ("nested_inside",a_nested|b_nested),("both_deep",same),
        ("other",r.positive)]
    for name,v in tests:
        z=active&v
        active&=~v
        uplift=None
        if r.name=="OrthoBench":
            w=r.weights[r.fi]
            uplift=w[z].sum()/w[r.positive].sum()
        yield dict(endpoint=r.name,scope=name,losses=int(z.sum()),contained=int((z&contained).sum()),
                   group_pairs=len(np.unique(np.minimum(a[z],b[z]).astype(np.int64)*len(mask)+np.maximum(a[z],b[z]))),
                   direct=int((z&ev["significant"]).sum()),profile=int((z&ev["profile_hit"]).sum()),
                   reciprocity=int((z&ev["reciprocal"]).sum()),ob_recall_ceiling=uplift)
    if active.any():
        raise ValueError("Unaccounted losses")


def run(d,dest,clock):
    with timed(clock,"scope"):
        pre,seq,can,phy,old=controls(d)
        post=cache(d,"R083","phy")
        g=post["groups"]
        lca=mapping(d)
        mask=composition(g,d.sp)[-1]
        loc=locations(g,d.sp,len(mask),lca)
        rows=[]
        for r in d.refs:
            result=Outcome(r,pairs=post["keys"]) if r.qfo else Outcome(r,groups=g)
            rows.extend(distinguish(r,result,pre,seq,can,phy,g,d.sp,lca,loc,mask,cache(d,"R005",r.name)))
    table(dest/"scope.tsv",rows)
    write(dest/"verified.json",dict(job=os.environ["SLURM_JOB_ID"],dataset=d.name,code=digest(__file__),
          source="R005,R083",clock=clock,files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("dataset")
    p.add_argument("run")
    args=p.parse_args()
    dest=REC/f"results/{args.run}"
    dest.mkdir(parents=True)
    clock={}
    with timed(clock,"read"):
        d=Dataset(args.dataset)
    run(d,dest,clock)
