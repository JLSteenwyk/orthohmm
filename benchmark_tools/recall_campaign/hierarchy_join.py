"""R609. Global single-copy lineages as explicit cross-root evidence, not new trees."""
import os
import sys
import time

import numpy as np

import hierarchy_reach as reach
from common import REC, digest, timed, write
from screen_outgroup import score
from bridge import unite

gh,ti = reach.gh,reach.gh.ti
FILTERS = ("all","single","majority","intact")


def features(g,size,single,model):
    key,ix = gh.sh.pairs(model)
    x,y = np.divmod(key,len(g))
    inter = g[x]!=g[y]
    key,ix,x,y = (col[inter] for col in (key,ix,x,y))
    member = g.astype(np.int64)*len(g)+model["lineage"]
    _,inverse,count = np.unique(member,return_inverse=True,return_counts=True)
    strength = count[inverse]/size[g]
    overlap = np.minimum(strength[x],strength[y])
    return dict(key=key,all=np.ones(len(x),bool),majority=overlap>.5,intact=overlap==1.,
                single=single[g[x]]&single[g[y]],**{k:model[k][ix] for k in ("gap","floor","affinity")})


def agree(a,b):
    keys,i,j = np.intersect1d(a["key"],b["key"],assume_unique=True,return_indices=True)
    return dict(key=keys,**{k:np.minimum(a[k][i],b[k][j]) for k in a if k!="key"})


def phases(data):
    order = np.lexsort((data["key"],-data["affinity"],-data["gap"],-data["floor"]))
    for tag,ok in (("any",data["all"]),("local",data["gap"]>=.1),("floor",data["floor"]>=.1)):
        for key in FILTERS:
            ids = order[(ok&data[key])[order]]
            yield tag+"."+key,ids


def selected(g,mask,size,keys,ids):
    x,y = np.divmod(keys[ids],len(g))
    a,b = g[x],g[y]
    roots,_,_ = unite(a,b,size,mask,False)
    extra = np.sort(keys[ids[roots[a]==roots[b]]])
    return roots[g],extra,int(np.sum(roots!=np.arange(len(size))))


def variants(ds,sp,g,stamps):
    size,_,high,mask = ti.composition(g,sp)
    current = {}
    for channel,method,model in reach.proposals(ds,stamps):
        current[method] = features(g,size,high==1,model)
        if method!="balanced":
            continue
        current["agreement"] = agree(current["peak"],current["balanced"])
        for member,z in current.items():
            t,u = time.monotonic(),time.process_time()
            for rule,ids in phases(z):
                new,extra,joins = selected(g,mask,size,z["key"],ids)
                cost = dict(proposed=len(ids),rejected=len(ids)-len(extra),
                            wall_s=time.monotonic()-t,cpu_s=time.process_time()-u)
                yield channel+"."+member+"."+rule,new,extra,joins,cost
                t,u = time.monotonic(),time.process_time()
        current = {}


def run(ds,dest):
    ti.validate()
    dest.mkdir()
    clock,stamps = {},{}
    with timed(clock,"input"):
        d = ti.Dataset(ds)
        old = ti.controls(d)[-1]["phy"]
        chosen = ti.cache(d,"R135","phy")
        _,check = gh.rc.prior("R606",ds)
    with timed(clock,"screen"):
        runs = variants(ds,d.sp,chosen["groups"],stamps)
        score(d,dest,chosen,old,runs)
    ti.validate()
    write(dest/"verified.json",dict(dataset=ds,clock=clock,job=os.environ["SLURM_JOB_ID"],
           code=digest(__file__),parent=check,sources=stamps,method=digest(gh.sh.__file__),
           files={"scores.tsv":digest(dest/"scores.tsv")}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
