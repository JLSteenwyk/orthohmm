"""R529. Validate both disjoint R528 strata and score all preregistered arms."""
from itertools import product
import os
import sys
import time

import numpy as np

import root_challenge_trees as t
from common import REC, digest, read, write, timed
from panel import rows
from reference import Dataset
from report import table
from screen_islands import controls
from screen_outgroup import score


def roster(d,p,g,prior,stamp):
    allow={(layer,scope):x for layer,scope,x in t.cap.c.layers(p)}
    total=allow["union","challenge"]
    seen=np.zeros_like(total)
    calls={}
    sources={}
    counts=t.check_prior(g,prior)
    inputs=None
    for stage,arm in (("R528a","pilot"),("R528b","rest")):
        folder=REC/f"results/{stage}-{d.name}"
        receipt=read(folder/"verified.json")
        if (receipt["source"]!=stamp or receipt["code"]!=digest(t.__file__) or
                receipt["dataset"]!=d.name or receipt["arm"]!=arm or
                any(digest(folder/k)!=v for k,v in receipt["files"].items())):
            raise ValueError("Unverified inference")
        sources[arm]=digest(folder/"verified.json")
        data=read(folder/"inputs.json")
        scheduled=sorted(data.pop("scheduled"))
        if inputs is not None and inputs!=data:
            raise ValueError("Different inference method")
        inputs=data
        with np.load(folder/"calls.npz") as f:
            index,offsets,keys,tags=(f[k] for k in ("index","offsets","keys","tags"))
        panel=list(rows(folder/"families.tsv"))
        if (len(scheduled)!=len(set(scheduled)) or len(index)!=len(panel) or
                [int(r["index"]) for r in panel]!=scheduled or index.tolist()!=scheduled or
                seen[index].any() or len(offsets)!=len(index)+1 or offsets[0]!=0 or
                offsets[-1]!=len(keys) or len(keys)!=len(tags) or np.any(np.diff(offsets)<0)):
            raise ValueError("Duplicate or missing inferences")
        seen[index]=True
        for i,a,b,r in zip(index,offsets,offsets[1:],panel):
            x,y,roots,original,k0,k1=[int(r[k]) for k in
                   ("x","y","roots","prior","kept_reference","kept_guarded")]
            q,bits=keys[a:b],tags[a:b]
            l,h=np.divmod(q,d.n)
            if (x!=p["x"][i] or y!=p["y"][i] or int(r["pilot"])!=int(arm=="pilot")
                  or int(r["strict"])!=int(allow["union","strict"][i])
                  or int(r["size"])!=p["size_x"][i]+p["size_y"][i] or roots<1
                  or original!=counts[x]+counts[y] or not 0<=min(k0,k1)<=max(k0,k1)<=original
                  or np.any(np.diff(q)<=0) or np.any(l>=h) or np.any(d.sp[l]==d.sp[h])
                  or np.any(np.minimum(g[l],g[h])!=x) or np.any(np.maximum(g[l],g[h])!=y)
                  or np.any((bits&3)==0) or np.any(((bits>>2)&bits)!=(bits>>2))
                  or int(r["cross_reference"])!=np.count_nonzero(bits&1)
                  or int(r["cross_guarded"])!=np.count_nonzero(bits&2)
                  or int(r["shared"])!=np.count_nonzero((bits&3)==3)
                  or int(r["high"])!=np.count_nonzero(bits==15)):
                raise ValueError("Calls do not match registered sources")
            if roots==1:
                calls[i]=(original==k0==k1,q,bits)
    if not np.array_equal(total,seen):
        raise ValueError("Not complete")
    return allow,calls,sources


def propose(p,g,allow,calls):
    for layer,scope,within,decision in product(("D","S","both"),("challenge","strict"),
                                      ("preserve","intact"),("guarded","agree","high")):
        w,c=time.monotonic(),time.process_time()
        name=".".join((layer,scope,within,decision))
        chosen=[i for i,(kept,q,bits) in calls.items() if allow[layer,scope][i]
                  and (within=="preserve" or kept)]
        new,_=t.cap.joint(g,p["x"][chosen],p["y"][chosen])
        cross=[np.empty(0,np.int64)]
        for i in chosen:
            _,q,bits=calls[i]
            mask={"guarded":(bits&2)>0,"agree":(bits&3)==3,"high":bits==15}[decision]
            cross.append(q[mask])
        extra=np.sort(np.concatenate(cross))
        cost=dict(requests=int(allow[layer,scope].sum()),conflicts=sum(not calls[i][0] for i in chosen),
                  wall_s=time.monotonic()-w,cpu_s=time.process_time()-c)
        yield name,new,extra,len(chosen),cost


def run(ds,dest):
    t.validate()
    dest.mkdir()
    clock={}
    with timed(clock,"inputs"):
        d=Dataset(ds)
        old,p,stamp=t.cap.sources(d)
        baseline=controls(d)[-1]["phy"]
        allow,calls,sources=roster(d,p,old["groups"],old["keys"],stamp)
    with timed(clock,"assess"):
        score(d,dest,old,baseline,propose(p,old["groups"],allow,calls))
    write(dest/"verified.json",dict(dataset=ds,job=os.environ["SLURM_JOB_ID"],clock=clock,
          source=stamp,trees=sources,code=digest(__file__),files={"scores.tsv":digest(dest/"scores.tsv")}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
