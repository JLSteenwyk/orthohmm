"""R630. A single assertion per clean product, nominated by HMM-family trees."""
import os
import sys

import numpy as np
import forced_projection as p
from common import REC, digest, read, timed, write
from report import table

s,f,ti = p.s,p.f,p.ti
NAMES = ("global","parents","parsimony","twice")


def contacts(sp,keys):
    n = len(sp)
    nc = int(sp.max())+1
    if n*nc>150_000_000:
        raise ValueError("Use a sparse reciprocal index")
    result = np.full((n,nc),-1,np.int32)
    x,y = np.divmod(keys,n)
    if (np.any(x<0) or np.any(x>=y) or np.any(sp[x]==sp[y]) or
            np.any(np.diff(keys)<=0)):
        raise ValueError("Invalid HMM matching")
    result[x,sp[y]] = y
    result[y,sp[x]] = x
    if np.any(result[x,sp[y]]!=y) or np.any(result[y,sp[x]]!=x):
        raise ValueError("Non-reciprocal HMM matching")
    return result


def candidates(sp,contexts):
    if len(contexts)!=3:
        raise ValueError("Missing a predeclared tree panel")
    for keys in contexts:
        x,y = np.divmod(keys,len(sp))
        if (np.any(x<0) or np.any(x>=y) or np.any(sp[x]==sp[y]) or
                np.any(np.diff(keys)<=0)):
            raise ValueError("Invalid candidate relation")
    keys,counts = np.unique(np.concatenate(contexts),return_counts=True)
    return (*contexts,keys[counts>=2])


def rival_counts(matches,g,sp,keys,idx,n):
    if len(idx)!=len(keys) or np.any(idx<0) or np.any(idx>=n):
        raise ValueError("Unknown offer")
    x,y = np.divmod(keys,len(g))
    def opposed(a,b):
        other = matches[a,sp[b]]
        return (other>=0)&(g[other]!=g[a])&(g[other]!=g[b])
    forward,reverse = opposed(x,y),opposed(y,x)
    return dict(rival=np.bincount(idx[forward|reverse],minlength=n),
                both=np.bincount(idx[forward&reverse],minlength=n))


def state(d):
    m,dirty,stamps,prior,g = s.state(d)
    contexts,stamps["trees"] = s.sources(d)
    layer,anchors,proof = next(f.maps(d.name))
    if layer!="base":
        raise ValueError("Unexpected HMM layer")
    stamps["map"] = proof
    return m,dirty,stamps,prior,g,contexts,anchors


def run(ds,dest):
    ti.validate()
    clock,capacity,stats = {},[],[]
    dest.mkdir()
    with timed(clock,"sources"):
        d = f.cl.Input(ds)
        m,dirty,stamps,old,g,contexts,hits = state(d)
        matches = contacts(d.sp,hits)
        layers = candidates(d.sp,contexts)
    for name,anchors in zip(NAMES,layers,strict=True):
        with timed(clock,"offers_"+name):
            links,counts = f.proposals(m,dirty,anchors)
            z,keys,idx = s.inventory(m,dirty,g,d.can,links,anchors,old["keys"],hits,layers[-1])
            z.update(rival_counts(matches,g,d.sp,keys,idx,len(z["x"])))
            if (np.any(z["rival"]+z["anchored"]>z["implied"]) or
                    np.any(z["both"]>z["rival"])):
                raise ValueError("Invalid rivalry")
            np.savez_compressed(dest/f"{name}.npz",**z)
            stats.append(dict(layer=name,**counts,opposed=int((z["rival"]>0).sum()),
                       double=int((z["both"]>0).sum()),confirmed=int((z["anchored"]>0).sum())))
        with timed(clock,"reach_"+name):
            truth = s.judge(d,g,old)
            for scope,mask in (("all",z["votes"]>0),("clean",z["rival"]==0),
                        ("direct",z["anchored"]>0),
                        ("clean_direct",(z["rival"]==0)&(z["anchored"]>0))):
                added = keys[mask[idx]]
                for r,before in truth:
                    result = s.capacity(r,before,g,z,mask,added)
                    capacity.append(dict(layer=name,scope=scope,endpoint=r.name,
                                 offers=int(mask.sum()),pairs=len(added),**result))
    table(dest/"capacity.tsv",capacity)
    table(dest/"costs.tsv",stats)
    ti.validate()
    write(dest/"verified.json",dict(dataset=ds,clock=clock,job=os.environ["SLURM_JOB_ID"],
          code=digest(__file__),parent=digest(s.__file__),sources=stamps,
          files={q.name:digest(q) for q in dest.iterdir()}))


def checked(d):
    folder,receipt = s.prior("R630",d.name)
    meta = read(folder/"verified.json")
    m,_,stamps,old,g,_,_ = state(d)
    if (digest(__file__)!=meta["code"] or stamps!=meta["sources"] or
            digest(s.__file__)!=meta["parent"]):
        raise ValueError("Unverified inventory")
    return m,old,g,receipt


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
