"""R523. Label-free species-pair calibration of Viterbi hits, not BLAST scores."""
import os
import sys

import numpy as np
from teacher_data import validate
from orthohmm.accuracy import load_accuracy_checkpoint,build_rbnh_edges
from common import REC,WORKING,frozen,digest,read,write,timed
from report import table


def fit(x,y):
    """Log upper-envelope regression; x=log product, y=log raw score."""
    if not len(x) or x.shape!=y.shape or not np.all(np.isfinite(x+y)):
        raise ValueError("Require finite aligned observations")
    bins=min(30,max(1,len(x)//200))
    indices=np.argsort(x,kind="stable")
    best=[]
    for band in np.array_split(indices,bins):
        take=max(1,(len(band)+19)//20)
        # Keep exact ties so the chosen upper envelope is order neutral.
        value=np.partition(y[band],-take)[-take]
        best.append(band[y[band]>=value])
    winners=np.concatenate(best)
    xs,ys=x[winners],y[winners]
    dx=xs-xs.mean()
    if bins>=2 and dx@dx>1.e-12:
        slope=float(np.clip((dx@(ys-ys.mean()))/(dx@dx),0.,1.))
        sparse=False
    else:
        slope=.5
        sparse=True
    return slope,float((ys-slope*xs).mean()),bins,len(xs),sparse


def calibrate(sp,q,t,s,lengths):
    if (np.any(s<=0) or not np.isfinite(s).all() or len(lengths)!=len(sp)
        or np.any(lengths<0) or len(q)!=len(t) or len(t)!=len(s)):
        raise ValueError("Invalid score table")
    m=int(sp.max())+1
    key=np.minimum(sp[q],sp[t]).astype(np.int32)*m+np.maximum(sp[q],sp[t])
    size=np.bincount(key,minlength=m*m)
    loc=np.r_[0,size.cumsum()]
    order=np.argsort(key,kind="stable")
    calibrated=s.astype(np.float64,copy=True)
    records=[]
    for k in np.flatnonzero(size):
        rows=order[loc[k]:loc[k+1]]
        ids=rows[q[rows]!=t[rows]]
        if len(ids)==0:
            continue
        prod=lengths[q[ids]].astype(np.float64)*lengths[t[ids]]
        if np.any(prod<1):
            raise ValueError("Empty protein in a positive match")
        x=np.log(prod)
        restored=s[ids]*np.sqrt(prod)
        raw=np.rint(restored)
        if np.any(np.abs(restored-raw)>=1.e-7) or np.any(raw<=0):
            raise ValueError("Non-integer Viterbi input")
        y=np.log(raw)
        slope,offset,bins,used,sparse=fit(x,y)
        updated=raw/np.exp(offset+slope*x)
        if not np.all(np.isfinite(updated)) or np.any(updated<=0):
            raise ValueError("Nonfinite calibrated weight")
        calibrated[ids]=updated
        a,b=divmod(int(k),m)
        records.append(dict(a=a,b=b,n=len(ids),bins=bins,top=used,slope=slope,
            offset=offset,sparse=sparse,integer_match=len(raw)))
    if sum(r["n"] for r in records)!=int(np.sum(q!=t)):
        raise ValueError("Lost calibration rows")
    return calibrated,records


def describe(records,sp,x,y,w,old):
    if len(x)!=len(y) or len(w)!=len(y) or np.any(x>=y) or np.any(w<=0) or not np.isfinite(w).all():
        raise ValueError("Malformed undirected edges")
    def packed(a,b):
        raw=a.astype(np.int64)*len(sp)+b
        if np.any(np.diff(raw)<=0):
            raw.sort()
            if np.any(np.diff(raw)<=0):
                raise ValueError("Duplicate edge")
        return raw
    keys=packed(x,y)
    historic=packed(old["x"],old["y"])
    overlap=0
    for i in range(0,len(keys),500000):
        k=keys[i:i+500000]
        overlap+=int(np.sum(historic[np.minimum(np.searchsorted(historic,k),len(historic)-1)]==k))
    fitted=np.array([r["slope"] for r in records if not r["sparse"] and r["a"]!=r["b"]])
    if not len(fitted):
        raise ValueError("No fitted pairs")
    return dict(hits=sum(r["n"] for r in records),integer_hits=sum(r["integer_match"] for r in records),
        pairs=len(records),sparse=sum(r["sparse"] for r in records),inter_fits=len(fitted),
        p10=float(np.quantile(fitted,.1)),p50=float(np.median(fitted)),p90=float(np.quantile(fitted,.9)),
        original=len(historic),calibrated=len(keys),shared=overlap,added=len(keys)-overlap,
        lost=len(historic)-overlap,cross=int(np.sum(sp[x]!=sp[y])))


def run(ds,dest):
    validate()
    dest.mkdir()
    clock={}
    with timed(clock,"input"):
        cp=frozen(ds)/"out"/WORKING/"high_sensitivity_checkpoint"
        names,sp,q,t,s=load_accuracy_checkpoint(cp)
        source=REC/f"results/R003-{ds}"
        trace=source/"trace.npz"
        original=REC/f"results/R001-{ds}"
        old=original/"rbnh.npz"
        if (read(source/"verified.json")["trace"]!=digest(trace)
            or read(original/"replay.json")["files"][old.name]!=digest(old)
            or digest(cp/"manifest.json")!=digest(frozen(ds,"seq")/"out"/WORKING/cp.name/"manifest.json")):
            raise ValueError("Changed hit data")
        lengths=np.load(trace)["lengths"]
    with timed(clock,"fit"):
        scores,records=calibrate(sp,q,t,s,lengths)
        table(dest/"fits.tsv",records)
    with timed(clock,"thresholds"):
        network=build_rbnh_edges(names,sp,q,t,scores)
        x,y,w=network.sources,network.targets,network.weights
    with timed(clock,"check"):
        stats=describe(records,sp,x,y,w,dict(np.load(old)))
        print(stats,flush=True)
        table(dest/"calibration.tsv",[stats])
    with timed(clock,"write"):
        np.savez(dest/"network.npz",x=x,y=y,weight=w)
    write(dest/"verified.json",dict(dataset=ds,job=os.environ["SLURM_JOB_ID"],clock=clock,
          code=digest(__file__),control=digest(old),lengths=digest(trace),
          inputs=digest(cp/"manifest.json"),files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
