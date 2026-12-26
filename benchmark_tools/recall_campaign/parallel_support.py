"""R201: distinguish repeatedly matched copy lineages from isolated RBH connections."""
import os
import sys

import numpy as np
from numba import njit
import orthohmm.orthohmm
import leidenalg._c_leiden

import backbone as bb
from common import REC, timed, write, digest
from family_space import compact
from reference import Dataset
from report import table
from scores import Outcome
from screen_bridge import get_hits
from screen_combine import cache
from screen_sparse import read_extra
from stress_cli import validate


def edges(d,g):
    prior=read_extra(d,"R053")
    h=bb.rec.leaders(d.sp,get_hits(d),tuple(prior[k] for k in ("x","y","score")))
    got=bb.backbone(g,d.sp,h)
    original=cache(d,"R090","edges")
    mask=g[original["x"]]==g[original["y"]]
    if any(not np.array_equal(a,original[k][mask]) for k,a in zip(("x","y","gap"),got)):
        raise ValueError("Different within-group reciprocal matches")
    return got,h


def repeated(g,sp,x,y):
    width=int(sp.max())+1
    lo,hi=np.minimum(sp[x],sp[y]),np.maximum(sp[x],sp[y])
    if np.any(g[x]!=g[y]) or np.any(lo==hi):
        raise ValueError("Expected within-group orthology edges")
    keys=(g[x].astype(np.int64)*width+lo)*width+hi
    _,ix,count=np.unique(keys,return_inverse=True,return_counts=True)
    return count[ix]>=2


@njit(cache=True)
def triangles(n,x,y):
    # Each vertex has at most one reciprocal neighbor per other species.
    # Hence common neighbors always represent distinct taxa.
    src=np.concatenate((x,y))
    dst=np.concatenate((y,x))
    degree=np.bincount(src,minlength=n)
    ptr=np.empty(n+1,np.int64)
    ptr[0]=0
    ptr[1:]=np.cumsum(degree)
    adj=dst[np.argsort(src)]
    marker=np.full(n,-1,np.int64)
    shared=np.zeros(len(x),np.int32)
    for i in range(len(x)):
        a,b=x[i],y[i]
        for j in range(ptr[a],ptr[a+1]):
            marker[adj[j]]=i
        for j in range(ptr[b],ptr[b+1]):
            if marker[adj[j]]==i:
                shared[i]+=1
    return shared


def graphs(g,sp,x,y,gap):
    for minimum in (.05,.15):
        i=np.flatnonzero(gap>=minimum)
        mask=repeated(g,sp,x[i],y[i])
        if minimum==.15:
            yield "all_15",i
        j=i[mask]
        name=str(int(minimum*100))
        yield "parallel_"+name,j
        common=triangles(len(sp),x[j],y[j])
        yield "triangle_"+name,j[common>0]
        yield "repeated_triangle_"+name,j[common>=2]


def endpoints(r,current):
    x,y=r.x[current.tp],r.y[current.tp]
    if r.macro:
        idx=np.array(sorted(current.fp),np.int64)
        a,b=r.x[idx],r.y[idx]
    else:
        pairs=sorted(current.fp)
        a,b=np.array([p[-2:] for p in pairs],np.int64).reshape(-1,2).T
    return x,y,a,b


def define(g,comp,major,shared,taxa,threshold):
    other=(shared>=threshold)&(2*shared>=taxa)
    change=np.zeros(int(g.max()+1),bool)
    change[g[other]]=True
    fixed=change[g]&((major==comp)|other[comp])
    return other,change,fixed


def opportunity(r,g,comp,change,fixed,calls):
    x,y,a,b=calls
    broken=(comp[x]!=comp[y])&fixed[x]&fixed[y]
    cut=(comp[a]!=comp[b])&fixed[a]&fixed[b]
    if np.any(g[x]!=g[y]) or np.any(g[a]!=g[b]):
        raise ValueError("Control does not cover all current calls")
    risk=np.zeros(len(change),bool)
    risk[g[x[broken]]]=True
    acted=change[g[a]]
    unfixed=acted&(~fixed[a]|~fixed[b])
    return dict(endpoint=r.name,tp=len(x),fp=len(a),tp_in_scope=int(change[g[x]].sum()),
           fp_in_scope=int(acted.sum()),certain_lost_tp=int(broken.sum()),
           certain_removed_fp=int(cut.sum()),ambiguous_fp=int(unfixed.sum()),
           fixed_same_fp=int(acted.sum()-cut.sum()-unfixed.sum()),
           parents_forcing_lost_tp=int(risk.sum()),
           optimistic_zero_tp_loss_fp=int(((cut|unfixed)&~risk[g[a]]).sum()))


def run(d,dest):
    validate()
    dest.mkdir()
    clock={}
    with timed(clock,"hits"):
        g=compact(cache(d,"R135","seq")["groups"])
        (x,y,gap),h=edges(d,g)
        refs=[(r,endpoints(r,Outcome(r,groups=g))) for r in d.refs]
        np.savez(dest/"prior.npz",offset=h.offsets,target=h.target,score=h.score,runner=h.runner_up,
                 groups=g,x=x,y=y,gap=gap)
    rows=[]
    with timed(clock,"cycles"):
        for name,selection in graphs(g,d.sp,x,y,gap):
            comp=bb.components(len(g),x[selection],y[selection],gap[selection],0.)
            major,shared,taxa,size=bb.cores(g,d.sp,comp)
            np.savez(dest/(name+".npz"),components=comp,edges=selection)
            for threshold in (3,5,8,10):
                _,change,fixed=define(g,comp,major,shared,taxa,threshold)
                for r,calls in refs:
                    rows.append(dict(graph=name,threshold=threshold,edges=len(selection),
                           affected=int(change.sum()),assigned=int(fixed.sum()),
                           ambiguous=int(change[g].sum()-fixed.sum()),**opportunity(r,g,comp,change,fixed,calls)))
    table(dest/"opportunity.tsv",rows)
    write(dest/"verified.json",dict(dataset=d.name,job=os.environ["SLURM_JOB_ID"],clock=clock,
          source=digest(__file__),base=digest(bb.__file__),files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(Dataset(sys.argv[1]),REC/"results"/sys.argv[2])
