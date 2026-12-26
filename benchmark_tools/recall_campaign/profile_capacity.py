"""R226. Profile-versus-profile opportunity before fitting any new model."""
import os
import sys
import numpy as np

from common import REC,digest,write,timed
from graft import locations
from reference import Dataset
from report import table
from scope import composition
from scores import Outcome
from screen_graft import mapping
from screen_combine import cache


def attributes(g,sp,lca,keys):
    n=len(g)
    size,taxa,high,masks=composition(g,sp)
    loc=locations(g,sp,len(size),lca)
    x,y=np.divmod(keys,n)
    if np.any(g[x]!=g[y]) or np.any(x>=y) or np.any(sp[x]==sp[y]) or np.any(np.diff(keys)<=0):
        raise ValueError("Inconsistent pair evidence")
    full=(high==1)&(np.bincount(g[x],minlength=len(size))==size*(size-1)//2)
    return dict(size=size,taxa=taxa,high=high,masks=masks,loc=loc,full=full)


def scopes(a,b,traits,lca):
    size,taxa,high,masks,loc,full=(traits[k] for k in ("size","taxa","high","masks","loc","full"))
    no_overlap=~np.any(masks[a]&masks[b],axis=1)
    ancestor=lca[loc[a],loc[b]]
    sisters=(ancestor!=loc[a])&(ancestor!=loc[b])
    if np.any(sisters&~no_overlap):
        raise ValueError("Clade overlap")
    profiles=(np.maximum(size[a],size[b])<=200)&(size[a]+size[b]<=300)
    simple=(high[a]==1)&(high[b]==1)
    complete=full[a]&full[b]
    two=np.minimum(taxa[a],taxa[b])>=2
    many=np.maximum(taxa[a],taxa[b])>=2
    double=(np.maximum(high[a],high[b])<=2)
    for scope,base in (("both",two),("one_or_more",many)):
        for domain,allowed in (("disjoint",no_overlap),("sisters",sisters),("overlap",~no_overlap)):
            for kind,eligible in (("all",profiles),("two_copy",double),("simple",simple),("complete",complete)):
                yield scope,domain,kind,profiles&base&allowed&eligible


def compute(d):
    src=cache(d,"R135","phy")
    g=src["groups"]
    lca=mapping(d)
    traits=attributes(g,d.sp,lca,src["keys"])
    for r in d.refs:
        base=Outcome(r,pairs=src["keys"]) if r.qfo else Outcome(r,groups=g)
        pos=np.flatnonzero(r.positive&r.eligible&~base.pred&(g[r.x]!=g[r.y]))
        a,b=g[r.x[pos]],g[r.y[pos]]
        for scope,domain,kind,valid in scopes(a,b,traits,lca):
            pred=base.pred.copy()
            pred[pos[valid]]=True
            possible=Outcome(r,pred=pred,fp=base.fp)
            yield dict(endpoint=r.name,scope=scope,domain=domain,kind=kind,fn=base.summary["fn"],
              n=int(valid.sum()),max_recall=possible.score[1],max_gain=possible.score[2]-base.score[2])


def run(d,dest):
    dest.mkdir()
    clock={}
    with timed(clock,"limits"):
        table(dest/"limits.tsv",list(compute(d)))
    write(dest/"verified.json",dict(dataset=d.name,clock=clock,job=os.environ["SLURM_JOB_ID"],
          source=digest(__file__),files={"limits.tsv":digest(dest/"limits.tsv")}))


if __name__=="__main__":
    run(Dataset(sys.argv[1]),REC/"results"/sys.argv[2])
