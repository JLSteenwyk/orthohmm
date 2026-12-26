"""R532. Exact, anchored gap tracts and alleles within competing species."""
import os
import sys
from unittest.mock import patch

from numba import njit
import numpy as np

import copy_contrast as model
from common import REC, digest, read, write, timed
from panel import rows
from report import table
from screen_combine import cache

CANONICAL=np.zeros(256,bool)
CANONICAL[list(b"ACDEFGHIKLMNPQRSTVWY")]=True


def characters(alignment,sp):
    """1 = exact gap, -1 = filled, 0 = unknown. Each run contributes once."""
    n,m=alignment.shape
    if (not n or not m or alignment.dtype!=np.uint8 or sp.shape!=(n,)
            or np.any(sp<0) or sp.dtype.kind not in "iu"):
        raise ValueError("Bad alignment")
    taxa=np.unique(sp,return_inverse=True)[1].reshape(-1)
    nt=int(taxa.max())+1
    gap=alignment==45
    gap0=np.pad(gap,((0,0),(1,1)))
    i,a=np.nonzero(gap0[:,1:]&~gap0[:,:-1])
    j,b=np.nonzero(~gap0[:,1:]&gap0[:,:-1])
    if not np.array_equal(i,j) or np.any(a>=b):
        raise ValueError("Unmatched run")
    # Prefix of nonstandard or absent characters. Same bounds for
    # both states; an overlapping but nonidentical gap is unobserved.
    invalid=np.empty((n,m+1),np.int32)
    invalid[:,0]=0
    np.cumsum(~CANONICAL[alignment],axis=1,dtype=np.int32,out=invalid[:,1:])
    keep=(a>=2)&(b+2<=m)
    i,a,b=i[keep],a[keep],b[keep]
    covered=(invalid[i,a-2]==invalid[i,a])&(invalid[i,b]==invalid[i,b+2])
    i,a,b=i[covered],a[covered],b[covered]
    code,col,count=np.unique(a*(m+1)+b,return_inverse=True,return_counts=True)
    col=col.reshape(-1)
    # Fast reject unique runs and tracts without two gap-bearing taxa.
    if len(code):
        remap=np.cumsum(count>=2)-1
        keep=count[col]>=2
        i,col=i[keep],remap[col[keep]]
        code=code[count>=2]
    absent=np.zeros((nt,len(code)),bool)
    absent[taxa[i],col]=True
    use=absent.sum(axis=0)>=2
    take=use[col]
    i,col=i[take],(np.cumsum(use)-1)[col[take]]
    absent,code=absent[:,use],code[use]
    a,b=np.divmod(code,m+1)
    state=-(invalid[:,a-2]==invalid[:,b+2]).astype(np.int8)
    state[i,col]=1
    present=np.zeros_like(absent)
    np.logical_or.at(present,taxa,state<0)
    good=present.sum(axis=0)>=2
    return (np.ascontiguousarray(state[:,good]),taxa,np.ascontiguousarray(absent[:,good]),
            np.ascontiguousarray(present[:,good]),np.stack((a[good],b[good]),axis=-1))


@njit(cache=True)
def count(state,taxa,absent,present,x,y):
    out=np.zeros((len(x),6),np.int32)
    for k in range(len(x)):
        a,b=x[k],y[k]
        for e in range(state.shape[1]):
            u,v=state[a,e],state[b,e]
            if u==0 or v==0:
                continue
            out[k,5]+=1
            if u==v:
                if u==1:
                    out[k,0]+=1
                    left=present[taxa[a],e]
                    right=present[taxa[b],e]
                    out[k,1]+=int(left or right)
                    out[k,2]+=int(left and right)
            else:
                out[k,3]+=1
                filled=a if u<0 else b
                out[k,4]+=int(absent[taxa[filled],e])
    return out


def evaluate(aligned,sp,x,y):
    if (len(x)!=len(y) or np.any(x<0) or np.any(y<0)
            or np.any(x>=len(sp)) or np.any(y>=len(sp)) or np.any(sp[x]==sp[y])):
        raise ValueError("Invalid pair list")
    state,taxa,absent,present,_=characters(aligned,sp)
    return count(state,taxa,absent,present,x,y)


def validate(values):
    shared,direct,both,different,opposed,covered=values.T
    if (not np.isfinite(values).all() or np.any(values<0) or np.any(values!=np.floor(values))
        or np.any((both>direct)|(direct>shared)|(opposed>different)|(shared+different>covered))):
        raise ValueError("Unexpected gap counts")


def run(ds,dest):
    model.validate()
    dest.mkdir()
    clock={}
    with timed(clock,"inputs"):
        d=model.Input(ds)
        names=list(d.ids)
        base=REC/f"results/R439-{ds}"
        receipt=read(base/"verified.json")
        if (receipt["code"]!=digest(model.__file__) or
                receipt["files"]["alignment.tsv"]!=digest(base/"alignment.tsv")):
            raise ValueError("Different source files")
        roster=list(rows(base/"alignment.tsv"))
    stats=[]
    # Reuse the R439 indexed loaders, not the original substitution statistic.
    with patch.object(model,"evaluate",evaluate):
        for kind,read_in in (("external",model.external),("internal",model.internal)):
            if kind=="internal" and ds!="qfo":
                continue
            with timed(clock,kind):
                data=read_in(d,names,stats)
                prior=cache(d,"R439",kind)
                if not np.array_equal(data["keys"],prior["keys"]):
                    raise ValueError("Unexpected roster")
                validate(data["values"])
                np.savez_compressed(dest/(kind+".npz"),keys=data["keys"],values=data["values"].astype(np.int32))
    for item,ref in zip(stats,roster,strict=True):
        item["shared"]=item.pop("opponents")
        item["discriminating"]=item.pop("comparisons")
        if any(str(item[k])!=ref[k] for k in ("kind","source","index","genes","columns","pairs","sha256")):
            raise ValueError("Wrong alignment")
    table(dest/"alignment.tsv",stats)
    write(dest/"verified.json",dict(dataset=ds,job=os.environ["SLURM_JOB_ID"],clock=clock,
           code=digest(__file__),roster=digest(base/"verified.json"),
           files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
