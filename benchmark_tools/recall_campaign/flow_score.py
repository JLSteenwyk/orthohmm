"""R220. Evaluate exact R219 roots and conservative corroborated calls."""
import os
import sys
import time

import numpy as np
from numba import njit
import orthohmm.orthohmm
import leidenalg._c_leiden
from orthohmm import recovery_evidence as rec

from common import REC,digest,write,timed
from flow_trees import MODES
from reference import Dataset,contains
from screen_combine import cache
from screen_islands import controls
from screen_outgroup import score
from score_shadow import validated
from stress_cli import validate


@njit(cache=True)
def corroborate(sp,h,keys):
    votes=np.zeros((len(keys),2),np.float32)
    for i,key in enumerate(keys):
        a,b=key//len(sp),key%len(sp)
        for j in (0,1):
            x,y=(a,b) if j==0 else (b,a)
            k=rec._find(sp,h,x,sp[y])
            if k>=0 and h.target[k]==y:
                votes[i,j]=1.-h.runner_up[k]/h.score[k]
            else:
                votes[i,j]=-1
    return votes


@njit(cache=True)
def group(g,keys):
    # All new calls involve only residual singletons. Do not infer
    # additional orthology by transitive closure of these relationships.
    n=len(g)
    size=np.bincount(g)
    head=np.arange(n,dtype=np.int32)
    rank=np.ones(n,np.int32)
    count=0
    for key in keys:
        a,b=key//n,key%n
        if size[g[a]]!=1 or size[g[b]]!=1:
            raise ValueError("Source no longer isolated")
        while head[a]!=a:
            a=head[a]
        while head[b]!=b:
            b=head[b]
        if a==b:
            continue
        if rank[a]<rank[b] or (rank[a]==rank[b] and a>b):
            a,b=b,a
        head[b]=a
        rank[a]+=rank[b]
        count+=1
    out=g.copy()
    for i in range(n):
        j=i
        while head[j]!=j:
            j=head[j]
        out[i]=g[j]
    return out,count


def evidence(arms,h,sp,prior):
    keys=np.unique(np.concatenate([a["keys"] for a in arms.values()]))
    n=len(keys)
    votes=np.zeros((n,3),np.int32)
    high=np.zeros((n,3),bool)
    tree=np.zeros_like(high)
    for j,key in enumerate(MODES):
        arm=arms[key]
        i=np.searchsorted(keys,arm["keys"])
        family=arm["family"][arm["keys"]//len(sp)]
        if (family<0).any() or np.any(np.diff(i)<=0):
            raise ValueError("Nonunique or unassigned calls")
        votes[i,j]=family+1
        high[i,j]=arm["high"]
        tree[i,j]=arm["tree"]
    v=np.sort(votes,axis=1)
    distinct=(v[:,0]>0).astype(int)+(v[:,1]>v[:,0])+(v[:,2]>v[:,1])
    return dict(keys=keys,votes=votes,high=high,tree=tree,distinct=distinct,
                margin=corroborate(sp,h,keys),parent=contains(prior,keys))


def rules(z):
    calls=z["votes"]>0
    count=calls.sum(axis=1)
    mx=z["margin"].max(axis=1)
    low=z["margin"].min(axis=1)
    high=z["high"].any(axis=1)
    tree=z["tree"].any(axis=1)
    unambiguous=(z["high"]|~calls).all(axis=1)
    for j,key in enumerate(MODES):
        for channel,subset in (("all",calls[:,j]),("tree",z["tree"][:,j]),
                               ("high",z["high"][:,j]),("replicated",calls[:,j]&(count>=2))):
            yield key+"_"+channel,subset
    for scope,base in (("any",count>=1),("majority",count>=2),("unanimous",count==3),
                       ("distinct",z["distinct"]>=2),("parent",z["parent"])):
        for tag,keep in (("all",base),("tree",tree),("high",high),("unambiguous",unambiguous),
                         ("direct",mx>=0),("mutual",low>=0),("gap",low>=.1),
                         ("high_direct",high&(mx>=0)),("strong",unambiguous&(low>=.1)),
                         ("replicate",z["parent"]&(z["distinct"]>=2)),
                         ("decisive",unambiguous&tree&(mx>=.2))):
            yield scope+"_"+tag,base&keep


def projections(g,arms,z):
    for name,a in arms.items():
        t=time.monotonic(),time.process_time()
        new=g[a["roots"]]
        if not np.all(np.bincount(g)[g[a["family"]>=0]]==1):
            raise ValueError("Recovered sources included")
        yield name+"_full",new,a["keys"],int((new!=g).sum()),dict(wall_s=time.monotonic()-t[0],
                   cpu_s=time.process_time()-t[1],from_tree=int(a["tree"].sum()),distinct=None)
    for tag,keep in rules(z):
        t=time.monotonic(),time.process_time()
        keys=z["keys"][keep]
        new,joins=group(g,keys)
        yield tag,new,keys,joins,dict(wall_s=time.monotonic()-t[0],cpu_s=time.process_time()-t[1],
                 from_tree=int(z["tree"][keep].any(axis=1).sum()),distinct=int((z["distinct"][keep]>=2).sum()))


def run(d,dest):
    validate()
    dest.mkdir()
    clock={}
    with timed(clock,"load"):
        before=controls(d)[-1]["phy"]
        source=cache(d,"R135","phy")
        prior=cache(d,"R201","prior")
        h=rec.Leaders(*(prior[k] for k in ("offset","target","score","runner")))
        old=validated(REC/f"results/R010-{d.name}")["pairs"]
        arms={k:cache(d,"R219",k) for k in MODES}
    with timed(clock,"evidence"):
        values=evidence(arms,h,d.sp,old)
        np.savez_compressed(dest/"evidence.npz",**values)
    with timed(clock,"score"):
        score(d,dest,source,before,projections(source["groups"],arms,values))
    write(dest/"verified.json",dict(dataset=d.name,job=os.environ["SLURM_JOB_ID"],clock=clock,
          code=digest(__file__),files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(Dataset(sys.argv[1]),REC/"results"/sys.argv[2])
