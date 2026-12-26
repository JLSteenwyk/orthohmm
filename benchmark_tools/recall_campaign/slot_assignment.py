"""R321. Alternative-aware alignment of unresolved species slots by bilateral HMM score."""
import os
import sys
import numpy as np
from numba import njit
from scipy.optimize import linear_sum_assignment
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components

import allocation_bound as graph
import track_evidence as evidence
from common import REC,digest,read,timed,write
from report import table

CAP = 128
FLOOR = 1e-8
MODELS = ("geometric","relative")


def optimum(edge):
    row,col = linear_sum_assignment(edge,maximize=True)
    return row,col,float(edge[row,col].sum())


def exclusion(edge):
    """A zero contributes nothing and therefore also represents abstention."""
    row,col,total = optimum(edge)
    active = edge[row,col]>0
    row,col = row[active],col[active]
    result = np.zeros(len(row))
    weights = edge.copy()
    for k,(i,j) in enumerate(zip(row,col)):
        weights[i,j] = 0.
        alternative = optimum(weights)[2]
        weights[i,j] = edge[i,j]
        loss = total-alternative
        tolerance = 1e-12*max(total,1.)
        if loss < -tolerance or loss>weights[i,j]+tolerance:
            raise ValueError("Unstable alternative optimum")
        if loss>tolerance:
            result[k] = min(1.,loss/weights[i,j])
    return row,col,result


def slots(keys,sp):
    """Each gene has a separate slot for each possible partner taxon."""
    n = len(sp)
    a,b = np.divmod(keys,n)
    tax = int(sp.max())+1
    if np.any(sp[a]==sp[b]) or np.any(a>=b) or np.any(np.diff(keys)<=0):
        raise ValueError("Not unique sorted cross-species edges")
    left = sp[a]<sp[b]
    k = a*tax+sp[b]
    t = b*tax+sp[a]
    return np.where(left,k,t),np.where(left,t,k)


def components(first,second):
    _,u = np.unique(first,return_inverse=True)
    _,v = np.unique(second,return_inverse=True)
    v += u.max(initial=-1)+1
    n = int(v.max(initial=-1))+1
    csr = csr_matrix((np.ones(len(v),np.int8),(u,v)),shape=(n,n))
    k,component = connected_components(csr,directed=False)
    group = component[u]
    if not np.array_equal(group,component[v]):
        raise ValueError("Split competing slot")
    order = np.argsort(group,kind="stable")
    sizes = np.bincount(group,minlength=k)
    return u,v,order,np.r_[0,np.cumsum(sizes)]


def assignments(first,second,weights,cap=CAP):
    if len(first)!=len(weights) or np.any(weights<=0) or not np.all(np.isfinite(weights)):
        raise ValueError("Not a positive matrix")
    u,v,order,offset = components(first,second)
    n = np.diff(offset)
    result = np.zeros_like(weights,dtype=np.float64)
    result[order[offset[:-1][n==1]]] = 1.
    oversized = np.zeros(len(first),bool)
    for idx in np.flatnonzero(n>1):
        edges = order[offset[idx]:offset[idx+1]]
        x,i = np.unique(u[edges],return_inverse=True)
        y,j = np.unique(v[edges],return_inverse=True)
        if max(len(x),len(y))>cap:
            oversized[edges] = True
            continue
        loc = np.full((len(x),len(y)),-1,np.int32)
        loc[i,j] = edges
        if not np.array_equal(loc[i,j],edges):
            raise ValueError("Repeated proposal")
        a = np.zeros_like(loc,dtype=np.float64)
        for arm in range(weights.shape[1]):
            a[i,j] = weights[edges,arm]
            ix,jx,margin = exclusion(a)
            result[loc[ix,jx],arm] = margin
    for arm in result.T:
        selected = arm>FLOOR
        if any(len(np.unique(x[selected]))!=int(selected.sum()) for x in (u,v)):
            raise ValueError("Double allocation")
    return result,oversized,dict(components=len(n),single=len(np.flatnonzero(n==1)),
         oversized_blocks=len(np.unique(np.searchsorted(offset[1:],np.flatnonzero(oversized[order]),
                                                         side="right"))),
         oversized_edges=int(oversized.sum()),max_edges=n.max(initial=0))


@njit(cache=True)
def normalized(keys,raw,sp,h):
    n = len(sp)
    relative = np.empty_like(raw)
    reciprocal = np.zeros(len(keys))
    for i,k in enumerate(keys):
        a,b = k//n,k%n
        margin = 1.
        for direction in range(2):
            x,y = (a,b) if direction==0 else (b,a)
            index = graph.rec._find(sp,h,x,sp[y])
            if index<0 or raw[i,direction]>h.score[index]+1e-12:
                raise ValueError("Unranked score")
            relative[i,direction] = raw[i,direction]/h.score[index]
            if h.target[index]!=y:
                margin = 0.
            else:
                margin = min(margin,1.-h.runner_up[index]/h.score[index])
        reciprocal[i] = margin
    return relative,reciprocal


def assign(sp,h,eligible,clock):
    with timed(clock,"matrix"):
        valid = np.all(eligible["weights"]>0,axis=1)
        keys,observed = eligible["keys"][valid],eligible["weights"][valid]
        relative,reciprocal = normalized(keys,observed,sp,h)
        weight = np.column_stack([np.sqrt(a[:,0]*a[:,1]) for a in (observed,relative)])
        first,second = slots(keys,sp)
    with timed(clock,"assign"):
        margin,large,stats = assignments(first,second,weight)
        keep = (margin>FLOOR).any(axis=1)
        result = dict(keys=keys[keep],margin=margin[keep],reciprocal=reciprocal[keep],
                      fraction=np.min(relative[keep],axis=1))
    return result,stats


def run(dataset,dest):
    graph.validate()
    dest.mkdir()
    clock = {}
    with timed(clock,"load"):
        d = graph.Input(dataset)
        g = graph.cache(d,"R135","phy")
        sp = d.sp
        tree = evidence.mapping(d)
        src = REC/f"results/R320-{dataset}/verified.json"
        if read(src)["code"]!=digest(graph.__file__):
            raise ValueError("Changed screen")
        eligible = graph.cache(d,"R320","eligible")
        prior = graph.cache(d,"R201","prior")
        h = graph.Leaders(*(prior[k] for k in ("offset","target","score","runner")))
    selection,stats = assign(sp,h,eligible,clock)
    with timed(clock,"anchors"):
        keys = selection["keys"]
        free = graph.vacant(sp,g["keys"])
        a,b = np.divmod(keys,d.n)
        if not np.all(free[a,sp[b]]&free[b,sp[a]]):
            raise ValueError("Existing call at risk")
        selection["tracks"] = evidence.observed(keys,sp,tree,h,evidence.tracks(sp,h))
        summary = []
        for name,margin in zip(MODELS,selection["margin"].T,strict=True):
            use = margin>FLOOR
            strong = margin>=.15
            summary.append(dict(model=name,**stats,admitted=len(eligible["keys"]),
                  bilateral=int(np.all(eligible["weights"]>0,axis=1).sum()),identified=int(use.sum()),
                  nonreciprocal=int((use&(selection["reciprocal"]<=0)).sum()),strong=int(strong.sum())))
        table(dest/"blocks.tsv",summary)
        np.savez_compressed(dest/"selection.npz",**selection)
    write(dest/"verified.json",dict(dataset=dataset,job=os.environ["SLURM_JOB_ID"],clock=clock,
          driver=digest(__file__),inputs=digest(src),anchor=digest(evidence.__file__),
          files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
