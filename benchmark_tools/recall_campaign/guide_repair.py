"""HMM guide analysis. Diagnostic sequence evidence only; no substitute for reconciliation."""
import numpy as np
from scipy.cluster.hierarchy import linkage
from scipy.spatial.distance import squareform

from partition import component_hits
from reference import packed


def distances(genes,x,y,s,strategy):
    """Score position in a family by normalized direct HMM hit and shared hits."""
    n=len(genes)
    i,j=np.searchsorted(genes,x),np.searchsorted(genes,y)
    a=np.zeros((n,n))
    np.maximum.at(a,(i,j),s)
    direct=np.maximum(a,a.T)
    if strategy=="direct":
        return direct
    if strategy!="diffusion":
        raise ValueError(strategy)
    # Each copy has a profile of HMM scores against the local family.
    # Include its strongest local match as the diagonal to avoid penalizing
    # true, isolated two-member subfamilies with no other neighbors.
    peak=direct.max(axis=1)
    np.fill_diagonal(direct,peak)
    b=direct/np.maximum(np.linalg.norm(direct,axis=1),1e-20)[:,None]
    cosine=b@b.T
    sim=.5*(direct+cosine*np.minimum.outer(peak,peak))
    np.fill_diagonal(sim,0.)
    return np.maximum(sim,sim.T)


def infer(genes,sp,similarity,min_score=0.,limit=1000):
    """Identify pairs separated by a disjoint-taxa split in the HMM guide."""
    ceiling=similarity.max()
    if not ceiling>min_score:
        return
    z=linkage(ceiling-squareform(similarity,checks=False),method="average")
    n=len(genes)
    groups={i:genes[i:i+1] for i in range(n)}
    masks=[1<<int(t) for t in sp[genes]]
    for i,(u,v,height,count) in enumerate(z):
        u,v=int(u),int(v)
        h=ceiling-height
        if h<=max(min_score,1e-10):
            break
        a,b=groups.pop(u),groups.pop(v)
        left,right=masks[u],masks[v]
        if count<=limit and not (left&right):
            yield packed(a[:,None],b[None,:],len(sp)).ravel(),h,int(count),min(len(a),len(b))
        groups[i+n]=np.concatenate((a,b))
        masks.append(left|right)


def guide(pre,can,sp,hits,strategy,cap=4000):
    free=(np.bincount(can)[can]==1)&(np.bincount(pre)[pre]>1)
    size=np.bincount(pre[free],minlength=int(pre.max())+1)
    active=free&(size[pre]>1)&(size[pre]<=cap)
    take=np.where(active,pre,-1).astype(np.int32)
    x,y,s,index=component_hits(take,hits)
    idx=np.flatnonzero(active)
    idx=idx[np.argsort(pre[idx],kind="stable")]
    labels,start,num=np.unique(pre[idx],return_index=True,return_counts=True)
    cuts=np.searchsorted(index,labels)
    ends=np.searchsorted(index,labels,side="right")
    rows=[]
    for left,right,offset,count in zip(cuts,ends,start,num):
        g=idx[offset:offset+count].astype(np.int32)
        if left==right or len(np.unique(sp[g]))<2:
            continue
        h=slice(left,right)
        sim=distances(g,x[h],y[h],s[h],strategy)
        rows.extend(infer(g,sp,sim,limit=cap))
    if not rows:
        return dict(keys=np.empty(0,np.int64),height=np.empty(0),size=np.empty(0,int),small=np.empty(0,int))
    n=np.array([len(r[0]) for r in rows])
    keys=np.concatenate([r[0] for r in rows])
    order=np.argsort(keys)
    assert np.all(np.diff(keys[order])>0)
    return dict(keys=keys[order],**{field:np.repeat([r[i] for r in rows],n)[order]
                                   for i,field in enumerate(("height","size","small"),1)})


def options(data,mutual,known):
    from reference import contains
    h=data["height"]
    rbh=contains(mutual,data["keys"])
    tree=contains(known,data["keys"])
    for floor in (0.,.5,1.,1.5,2.,2.5,3.,4.):
        base=h>=floor
        for label,mask in (("any",base),("small",base&(data["size"]<=32)),
                           ("rbh",base&rbh),("tree",base&tree),
                           ("replicated",base&(data["small"]>=2)),
                           ("evidence",base&(tree|rbh))):
            yield label+str(floor),mask
