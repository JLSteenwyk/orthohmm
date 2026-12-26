"""R238. Whole-group precision opportunity, an oracle and NOT a proposed algorithm."""
import itertools
import os
import sys

import numpy as np

from common import REC,digest,timed,write
from graft import locations
from reference import Dataset,by_group
from report import table
from scope import composition
from scores import Outcome
from screen_combine import cache
from screen_graft import mapping


def identify(g,x,y):
    a,b=g[x],g[y]
    return np.minimum(a,b).astype(np.int64)*len(g)+np.maximum(a,b)


def classify(g,sp,lca,a,b):
    size,taxa,high,masks=composition(g,sp)
    pos=locations(g,sp,len(size),lca)
    overlap=np.any(masks[a]&masks[b],axis=1)
    basal=(pos[a]==len(lca)-1).astype(int)+(pos[b]==len(lca)-1)
    common=lca[pos[a],pos[b]]
    down=(common==pos[a])|(common==pos[b])
    multi=(taxa[a]>=2)&(taxa[b]>=2)
    small=(np.maximum(size[a],size[b])<=200)&(size[a]+size[b]<=300)
    peer=(pos[a]==pos[b])
    if np.any(overlap&~down):
        raise ValueError("Species tree inconsistent with group contents")
    return dict(all=down|~down,disjoint=~overlap,overlap=overlap,
         overlap_no_basal=overlap&(basal==0),overlap_one_basal=overlap&(basal==1),
         overlap_two_basal=overlap&(basal==2),overlap_same_clade=overlap&peer,
         overlap_nested=overlap&~peer,multi=multi&small,multi_overlap=multi&small&overlap,
         multi_same=multi&small&overlap&peer,multi_nested=multi&small&overlap&~peer,
         multi_internal=multi&small&overlap&(basal==0),
         multi_one_basal=multi&small&overlap&(basal==1),
         multi_basal=multi&small&overlap&(basal==2),
         internal_or_one_basal=(basal<=1),no_parallel_basal=~overlap|(basal<=1))


def price(ref,g,keys,benefits):
    """Count newly asserted negatives of an all-cross-pairs source join once per endpoint unit."""
    a,b=np.divmod(keys,len(g))
    if ref.name=="OrthoBench":
        size=np.bincount(g)
        count=np.zeros(len(keys),np.int64)
        cost=np.zeros(len(keys),float)
        for i,genes in ref.groups.items():
            hit=np.bincount(g[list(genes)],minlength=len(size))
            ignore=np.bincount(g[list(ref.excluded[i])],minlength=len(size))
            other=size-hit-ignore
            both=hit[a]*other[b]+hit[b]*other[a]
            count+=both
            cost+=both*ref.weights[i]
        return count,cost
    if ref.name=="Three Kingdoms":
        size=np.bincount(g[list(ref.selected)],minlength=len(g))
        c=size[a]*size[b]-benefits
    elif ref.name=="VGNC":
        by=by_group(g,ref.selected)
        c=np.array([len(ref.vgnc_negatives(itertools.product(by[x],by[y])))
                  for x,y in zip(a,b)],np.int64)
    elif ref.macro:
        edge=ref.eligible&~ref.positive
        others=identify(g,ref.x[edge],ref.y[edge])
        added=others[np.isin(others,keys)]
        c=np.bincount(np.searchsorted(keys,added),minlength=len(keys))
    else:
        raise ValueError(ref.name)
    if np.any(c<0):
        raise ValueError("Bad reference-product counts")
    return c,c.astype(float)


def fractional(counts,benefits,costs):
    """Allow fractional joins and ignore conflicts and transitivity: optimistic envelope."""
    tp,fp,fn=counts
    if min(counts)<0 or not tp>0 or np.any(benefits<=0) or np.any(costs<0):
        raise ValueError("Invalid marginals")
    order=np.argsort(costs/benefits,kind="stable")
    tp0,fp0,total=tp,fp,tp+fn
    f=2*tp/(total+tp+fp)
    for i in order:
        gain,cost=benefits[i],costs[i]
        # Preserve tp0/(tp0+fp0). Cost per gained unit is nondecreasing.
        need=tp0*cost-fp0*gain
        room=fp0*tp-tp0*fp
        scale=1. if need<=0 else max(0.,min(1.,room/need))
        tp+=scale*gain
        fp+=scale*cost
        f=max(f,2*tp/(total+tp+fp))
        if scale<1:
            break
    return dict(precision_max_recall=tp/total,precision_max_f1=f)


def analyze(ref,g,prior,lca):
    before=Outcome(ref,pairs=prior) if ref.qfo else Outcome(ref,groups=g)
    outside=ref.positive&ref.eligible&~before.pred&(g[ref.x]!=g[ref.y])
    index=np.flatnonzero(outside)
    keys,via,benefits=np.unique(identify(g,ref.x[index],ref.y[index]),return_inverse=True,return_counts=True)
    a,b=np.divmod(keys,len(g))
    errors,cost=price(ref,g,keys,benefits)
    weighted=(ref.name=="OrthoBench")
    gain=(np.bincount(via,weights=ref.weights[ref.fi[index]]) if weighted else benefits.astype(float))
    counts=(before.counts*ref.weights[:,None] if weighted else before.counts).sum(axis=0)
    if not ref.macro and abs(counts[0]/(counts[0]+counts[1])-before.score[0])>1.e-12:
        raise ValueError("Wrong weighting")
    for scope,mask in classify(g,ref.sp,lca,a,b).items():
        clean=mask&(errors==0)
        only=before.pred.copy()
        only[index[clean[via]]]=True
        oracle=Outcome(ref,pred=only,fp=before.fp)
        out={} if ref.macro else fractional(counts,gain[mask],cost[mask])
        yield dict(endpoint=ref.name,scope=scope,fn=before.summary["fn"],group_pairs=int(mask.sum()),
              clean_pairs=int(clean.sum()),mixed_pairs=int((mask&~clean).sum()),
              available=int(benefits[mask].sum()),clean_tp=int(benefits[clean].sum()),
              all_join_fp=int(errors[mask].sum()),clean_f1=oracle.score[2],
              clean_dr=oracle.score[1]-before.score[1],clean_df=oracle.score[2]-before.score[2],
              **out)


def run(d,dest):
    dest.mkdir()
    clock={}
    with timed(clock,"source"):
        source=cache(d,"R135","phy")
        lca=mapping(d)
    with timed(clock,"upper"):
        table(dest/"merger.tsv",[x for r in d.refs for x in analyze(r,source["groups"],source["keys"],lca)])
    write(dest/"verified.json",dict(dataset=d.name,clock=clock,job=os.environ["SLURM_JOB_ID"],
          code=digest(__file__),files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(Dataset(sys.argv[1]),REC/"results"/sys.argv[2])
