"""R526. Whole-root challenges nominated by stable HMM votes across target taxa."""
import os
import sys

from numba import njit
import numpy as np

import conditional_graph as source
from common import REC,digest,read,write,timed,WORKING
from panel import rows
from report import table
from scope import composition
from screen_combine import cache
from teacher_data import Input


def rescale(sp,q,t,s,lengths,fits):
    m=int(sp.max())+1
    slope=np.full((m,m),np.nan)
    bias=np.full_like(slope,np.nan)
    for r in fits:
        a,b=int(r["a"]),int(r["b"])
        if np.isfinite(slope[a,b]):
            raise ValueError("Repeated taxon pair")
        slope[a,b]=slope[b,a]=float(r["slope"])
        bias[a,b]=bias[b,a]=float(r["offset"])
    scores=np.empty(len(s))
    for start in range(0,len(s),1000000):
        stop=min(len(s),start+1000000)
        x,y=q[start:stop],t[start:stop]
        a,b=sp[x],sp[y]
        prod=lengths[x].astype(np.float64)*lengths[y]
        raw=np.rint(s[start:stop]*np.sqrt(prod))
        block=raw/np.exp(bias[a,b]+slope[a,b]*np.log(prod))
        if not (np.isfinite(block[x!=y])&(block[x!=y]>0)).all():
            raise ValueError("Uncalibrated external hit")
        scores[start:stop]=block
    return scores


@njit(cache=True)
def nominate(g,sp,q,t,s,c):
    m=sp.max()+1
    n=len(sp)*m
    selected=np.full((2,n),-1,np.int32)
    best=np.zeros((2,n),np.float64)
    external=np.zeros((2,n),np.float64)
    for j in range(len(q)):
        i,v=q[j],t[j]
        if i==v:
            continue
        key=i*m+sp[v]
        for model in range(2):
            value=s[j] if model==0 else c[j]
            if value>best[model,key]:
                best[model,key]=value
            if g[i]==g[v]:
                continue
            if value>external[model,key]:
                external[model,key]=value
                selected[model,key]=g[v]
            elif value==external[model,key] and selected[model,key]!=g[v]:
                selected[model,key]=-2
    count=0
    attempts=np.zeros(len(g),np.int32)
    for k in range(n):
        if selected[0,k]!=-1:
            attempts[k//m]+=1
        if selected[0,k]>=0 and selected[0,k]==selected[1,k]:
            count+=1
    genes=np.empty(count,np.int32)
    hosts=np.empty(count,np.int32)
    votes=np.empty(count,np.float64)
    wins=np.empty(count,np.bool_)
    j=0
    for k in range(n):
        if selected[0,k]<0 or selected[0,k]!=selected[1,k]:
            continue
        i=k//m
        genes[j]=i
        hosts[j]=selected[0,k]
        a=external[0,k]/best[0,k]
        b=external[1,k]/best[1,k]
        votes[j]=np.sqrt(a*b)/attempts[i]
        wins[j]=a==1. and b==1.
        j+=1
    return genes,hosts,votes,wins,attempts


def dominant(group,weight,n):
    """Unique maximum in a row. Include even roots without a reverse vote."""
    peak=np.zeros(n)
    np.maximum.at(peak,group,weight)
    flag=weight==peak[group]
    return flag&(np.bincount(group[flag],minlength=n)[group]==1)


def pairs(g,sp,genes,hosts,votes,wins):
    size,rich,_,masks=composition(g,sp)
    n=len(size)
    if (np.any(g[genes]==hosts) or not np.isfinite(votes).all() or
            np.any(votes<=0) or np.any(np.bincount(genes,weights=votes)>1+1e-10)):
        raise ValueError("Invalid voting mass")
    if not len(genes):
        raise ValueError("No votes")
    codes=g[genes].astype(np.int64)*n+hosts
    order=np.argsort(codes,kind="stable")
    # Genes were supplied in ascending order; count each source member once.
    key,start=np.unique(codes[order],return_index=True)
    a,b=np.divmod(key,n)
    strength=np.add.reduceat(votes[order],start)/size[a]
    left=dominant(a,strength,n)
    winner=np.logical_or.reduceat(wins[order],start)
    member=genes[order]
    if np.any(np.diff(genes)<0):
        raise ValueError("Votes not grouped by protein")
    diff=np.r_[True,member[1:]!=member[:-1]]
    diff[start]=True
    count=np.add.reduceat(diff.astype(np.int32),start)
    reverse=b*n+a
    idx=np.minimum(np.searchsorted(key,reverse),len(key)-1)
    mutual=key[idx]==reverse
    score=np.where(mutual,np.sqrt(strength*strength[idx]),0.)
    overall=dominant(a,score,n)&mutual
    dlayer=mutual&left&left[idx]
    slayer=overall&overall[idx]
    take=(a<b)&(dlayer|slayer)
    i=np.flatnonzero(take)
    j=idx[take]
    x,y=a[take],b[take]
    for mask in (dlayer,slayer):
        if len(np.unique(a[mask]))!=int(mask.sum()):
            raise ValueError("Non-disjoint challenges")
    if (np.any(count>size[a]) or np.any(strength>1+1e-10) or
            np.any(key[i]!=reverse[j])):
        raise ValueError("Bad inverse")
    selected=dict(x=x.astype(np.int32),y=y.astype(np.int32),
        size_x=size[x],size_y=size[y],taxa_x=rich[x],taxa_y=rich[y],
        overlap=np.any(masks[x]&masks[y],axis=1),
        distinct=(rich[x]>=2)|(rich[y]>=2)|~np.any(masks[x]&masks[y],axis=1),
        strength_x=strength[i],strength_y=strength[j],
        votes_x=count[i],votes_y=count[j],win_x=winner[i],win_y=winner[j],
        D=dlayer[i],S=slayer[i])
    return selected,len(key),int(mutual.sum()//2)


def layers(p):
    inside=(p["size_x"]+p["size_y"]<=250)
    useful=(inside&p["overlap"]&p["distinct"]&
            (np.maximum(p["votes_x"],p["votes_y"])>=2))
    strict=(useful&(2*p["votes_x"]>=p["size_x"])&(2*p["votes_y"]>=p["size_y"])&
            p["win_x"]&p["win_y"])
    for method,ok in (("D",p["D"]),("S",p["S"]),("both",p["D"]&p["S"]),("union",p["D"]|p["S"])):
        yield method,"within_cap",ok&inside
        yield method,"challenge",ok&useful
        yield method,"strict",ok&strict


def challenge(sp,g,q,t,s,calibrated):
    genes,hosts,votes,wins,tries=nominate(g,sp,q,t,s,calibrated)
    selected,directed,mutual=pairs(g,sp,genes,hosts,votes,wins)
    return selected,dict(attempts=int(tries.sum()),valid=len(genes),
        voters=int(np.unique(genes).size),directed=directed,mutual=mutual)


def run(ds,dest):
    source.validate()
    dest.mkdir()
    clock={}
    with timed(clock,"inputs"):
        d=Input(ds)
        parent=REC/f"results/R523-{ds}"
        meta=read(parent/"verified.json")
        fits=parent/"fits.tsv"
        trace=REC/f"results/R003-{ds}/trace.npz"
        cp=d.out/WORKING/"high_sensitivity_checkpoint"
        if (meta["code"]!=digest(source.__file__) or meta["files"][fits.name]!=digest(fits)
            or meta["lengths"]!=digest(trace) or meta["inputs"]!=digest(cp/"manifest.json")):
            raise ValueError("Source changed")
        names,sp,q,t,s=source.load_accuracy_checkpoint(cp)
        if list(d.ids)!=names or not np.array_equal(sp,d.sp):
            raise ValueError("Census changed")
        g=cache(d,"R135","phy")["groups"]
        length=np.load(trace)["lengths"]
    with timed(clock,"restore"):
        calibrated=rescale(sp,q,t,s,length,rows(fits))
    with timed(clock,"challenge"):
        p,counts=challenge(sp,g,q,t,s,calibrated)
        stats=[]
        for method,scope,mask in layers(p):
            size=(p["size_x"]+p["size_y"])[mask]
            stats.append(dict(layer=method,scope=scope,n=len(size),genes=int(size.sum()),
               largest=int(size.max(initial=0)),potential=int((p["size_x"][mask]*p["size_y"][mask]).sum()),
               **counts))
        print(stats[-2],flush=True)
        table(dest/"census.tsv",stats)
        np.savez_compressed(dest/"pairs.npz",**p)
    write(dest/"verified.json",dict(dataset=ds,job=os.environ["SLURM_JOB_ID"],clock=clock,
          code=digest(__file__),source=digest(parent/"verified.json"),
          labels=digest(REC/f"results/R135-{ds}/phy.npz"),
          files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
