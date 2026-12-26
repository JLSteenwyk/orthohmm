"""R231. Whole-source disjoint root joins supported by reciprocal profile evidence."""
import os
import sys
import time

import numpy as np
from numba import njit
import profile_window as window
from common import REC,write,digest,timed
from screen_combine import cache
from screen_islands import controls
from screen_outgroup import score
from reference import Dataset


@njit(cache=True)
def cross(left,right,order,offset):
    n=len(order)
    counts=np.diff(offset)
    out=np.empty((counts[left]*counts[right]).sum(),np.int64)
    k=0
    for x,y in zip(left,right):
        if counts[x]==0 or counts[y]==0:
            raise ValueError("Missing root")
        for i in range(offset[x],offset[x+1]):
            for j in range(offset[y],offset[y+1]):
                a,b=order[i],order[j]
                out[k]=min(a,b)*n+max(a,b)
                k+=1
    return np.sort(out)


def policies(z):
    # Any cross-source assertions are separate from an arbitrary merge of clusters.
    simple=z["simple"]
    siblings=z["separate"]
    for group,rep in (("simple",simple),("split",siblings),("either",simple|siblings)):
        use=(~z["overlap"])&z["eligible"]&rep
        for tag,raw,cover in (("raw",z["raw"],z["coverage"]),
                     ("excess",z["raw"]-z["reverse"],z["coverage"]),
                     ("seq",z["sequence"],z["seq_coverage"])):
            for domain in ("all","disjoint"):
                gap=z[domain+"_"+tag]
                threshold=use&(gap>0)&(raw>=20)
                covered=threshold&(cover>=.5)
                for rule,accept in (("base",threshold),("half",covered),
                    ("reciprocal",covered&z["reciprocal"]),("margin",covered&(gap>=.2)),
                    ("strong",covered&(gap>=.2)&(raw>=50)&(z["ratio"]>=.6)),
                    ("independent",covered&z["both"]&(gap>=.15)&(z["effective"]>=1.5)),
                    ("similar",covered&(cover>=.75)&(raw>=50)&(gap>=.1))):
                    yield "_".join((group,tag,domain,rule)),accept


def predictions(g,z):
    offset=np.r_[0,np.cumsum(np.bincount(g))]
    order=np.argsort(g,kind="stable")
    for name,selected in policies(z):
        t=time.monotonic(),time.process_time()
        x,y=z["x"][selected],z["y"][selected]
        if np.unique(np.r_[x,y]).size!=2*len(x):
            raise ValueError("Conflicting or transitive assignments")
        labels=np.arange(len(offset)-1,dtype=g.dtype)
        labels[y]=x
        new=labels[g]
        add=cross(x,y,order,offset)
        yield name,new,add,len(x),dict(wall_s=time.monotonic()-t[0],cpu_s=time.process_time()-t[1],
                      single_copy_joins=int(z["simple"][selected].sum()),
                      separate_clade_joins=int(z["separate"][selected].sum()))


def run(d,dest):
    window.col.bank.validate()
    dest.mkdir()
    clock={}
    with timed(clock,"input"):
        before=controls(d)[-1]["phy"]
        source=cache(d,"R135","phy")
        z=cache(d,"R230","features")
    with timed(clock,"score"):
        score(d,dest,source,before,predictions(source["groups"],z))
    write(dest/"verified.json",dict(dataset=d.name,job=os.environ["SLURM_JOB_ID"],clock=clock,
          code=digest(__file__),files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(Dataset(sys.argv[1]),REC/"results"/sys.argv[2])
