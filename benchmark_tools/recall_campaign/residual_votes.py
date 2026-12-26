"""Pool support across residual-only reciprocal components, by target species."""
import numpy as np

from backbone import components,cores
from lineage_votes import coverage
from parallel_support import define


def pool(n,which,taxon,dst,width):
    # Subfamilies that disagree on a target species cannot count it as
    # support for any placement. Keep contested taxa in the denominator.
    keys=which.astype(np.int64)*width+taxon
    bins,j=np.unique(keys,return_inverse=True)
    lower=np.full(len(bins),n,np.int32)
    upper=np.full(len(bins),-1,np.int32)
    np.minimum.at(lower,j,dst)
    np.maximum.at(upper,j,dst)
    same=lower==upper
    parents=bins//width
    total=np.bincount(parents,minlength=n)
    offers,number=np.unique(parents[same]*n+lower[same],return_counts=True)
    orig,target=np.divmod(offers,n)
    best=np.zeros(n,np.int32)
    np.maximum.at(best,orig,number)
    win=best[orig]==number
    choice=np.full(n,-1,np.int32)
    choice[orig[win]]=target[win]
    choice[np.bincount(orig[win],minlength=n)>1]=-1
    return choice,best,total


def aggregate_hits(sp,g,h,residual,fixed):
    items=np.flatnonzero(residual)
    starts=h.offsets[items]
    sizes=h.offsets[items+1]-starts
    i=np.repeat(items,sizes)
    index=np.arange(len(i),dtype=np.int64)+np.repeat(starts-np.cumsum(sizes)+sizes,sizes)
    j=h.target[index]
    keep=(g[i]==g[j])&fixed[j]&(sp[i]!=sp[j])&(h.score[index]>0.)&(h.runner_up[index]<=.95*h.score[index])
    return i[keep],j[keep]


def plans(g,sp,h,comp,x,y,gap):
    n=len(g)
    major,shared,taxa,_=cores(g,sp,comp)
    _,change,fixed=define(g,comp,major,shared,taxa,10)
    residual=change[g]&~fixed
    both,bcount,size=coverage(g,sp,fixed,comp)
    a,b=aggregate_hits(sp,g,h,residual,fixed)
    width=int(sp.max())+1
    mask=residual[x]&residual[y]
    sources=(("parallel",comp),("all",components(n,x[mask],y[mask],gap[mask],.15)))
    for name,line in sources:
        for shared_only in (False,True):
            hits=both[b] if shared_only else np.ones(len(a),bool)
            chosen,win,total=pool(n,line[a[hits]],sp[b[hits]],comp[b[hits]],width)
            placed=np.where(residual,chosen[line],comp)
            for v,f,half in ((1,1.,0),(2,.75,0),(3,.6,0),(5,.6,0),(3,.6,1)):
                ban=(chosen==-1)|(win<v)|(win<total*f)
                ok=change.copy()
                ok[g[residual&ban[line]]]=False
                if half:
                    ok&=2*bcount[:len(ok)]>=size[:len(ok)]
                if np.any(placed[ok[g]]<0):
                    raise ValueError("Unplaced member")
                yield f"{name}_{int(shared_only)}_{v}_{f}_{half}",np.where(ok[g],n+placed,g),int(ok.sum())
