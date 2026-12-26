"""R281a. Opportunity after whole-source assignment; ceiling deliberately ignores errors."""
import os
import sys

import numpy as np

import branch_screen as screen
from common import REC,digest,timed,write
from flow_capacity import ceiling
from reference import Dataset,contains
from report import table
from scores import Outcome
from screen_combine import cache
from screen_graft import mapping
from stress_cli import validate


def vote(g,link,hits):
    n = len(g)
    size = np.bincount(g)
    candidates = np.flatnonzero(link["preferred"])
    x,y = np.divmod(link["keys"][candidates],len(size))
    code = x*n+y
    eligible = np.repeat(link["preferred"],np.diff(link["offset"]))
    best = eligible&link["preferred_hit"]
    chosen = np.repeat(np.arange(len(candidates)),np.diff(link["offset"])[candidates])
    valid = link["preferred_hit"][eligible]
    labels = chosen[valid]
    q,_,s = hits
    ids = link["rows"][best]
    def total(flag):
        use = ids[flag]
        key = labels[flag]*n+q[use]
        j = np.argsort(key,kind="stable")
        unique,start = np.unique(key[j],return_index=True)
        weight = np.maximum.reduceat(s[use[j]],start)
        return np.bincount(unique//n,weights=weight,minlength=len(candidates))
    direct = link["direct"][best]
    first = total(direct)/size[x]
    other = total(~direct)/size[y]
    if np.any(first<=0) or np.any(other<=0):
        raise ValueError("Mutual preference missing")
    strength = np.sqrt(first*other)
    return code[screen.independent(n,code,np.lexsort((code,-strength)))]


def allowed(g,sp,info,lca,code,x,y,pairs):
    n = len(g)
    loc = info[-1]
    a,b = g[x].astype(np.int64),g[y].astype(np.int64)
    above = loc[a]>loc[b]
    parent,child = np.where(above,a,b),np.where(above,b,a)
    outer = lca[sp[np.where(above,x,y)],loc[child]]!=loc[child]
    return contains(code,parent*n+child)&(outer if pairs else True)


def plan(g,sp,info,lca,link,hits,active):
    a = vote(g,link,hits)
    mask = np.ones(len(active["x"]),bool)
    _,b = screen.choose(g,active,mask,False)
    for name,code in (("A",a),("G",b)):
        x,y = np.divmod(code,len(g))
        p,t = info[-1][x],info[-1][y]
        if (np.any(np.diff(code)<=0) or np.unique(np.r_[x,y]).size!=2*len(code)
                or np.any(p==t) or np.any(lca[p,t]!=p) or np.any(info[0][x]+info[0][y]>300)):
            raise ValueError("Invalid local assignment")
        yield name,code


def run(d,dest):
    validate()
    dest.mkdir()
    clock = {}
    with timed(clock,"assignment"):
        src = cache(d,"R135","phy")
        g = src["groups"]
        lca = mapping(d)
        info = screen.traits(g,d.sp,lca)
        arms = dict(plan(g,d.sp,info,lca,cache(d,"R279","local"),screen.get_hits(d),
                         cache(d,"R280","pivots")))
        np.savez(dest/"edges.npz",**arms)
    with timed(clock,"opportunity"):
        rows = []
        for r in d.refs:
            before = Outcome(r,pairs=src["keys"]) if r.qfo else Outcome(r,groups=g)
            for label,code in arms.items():
                bits = allowed(g,d.sp,info,lca,code,r.x,r.y,r.qfo)
                a,b = np.divmod(code,d.n)
                size = info[0][a]+info[0][b]
                rows.append(dict(experiment=label,blocks=len(code),genes=int(size.sum()),
                    largest=int(size.max(initial=0)),endpoint=r.name,**ceiling(r,before,bits)))
        table(dest/"limits.tsv",rows)
    write(dest/"verified.json",dict(job=os.environ["SLURM_JOB_ID"],dataset=d.name,clock=clock,
         source=digest(__file__),inputs=digest(screen.__file__),files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(Dataset(sys.argv[1]),REC/"results"/sys.argv[2])
