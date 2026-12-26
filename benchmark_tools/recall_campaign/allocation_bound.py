"""R320. Conditional ceilings for bipartite HMM assignment; truth never enters graph construction."""
import os
import sys

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_bipartite_matching

from track_evidence import Input,Leaders,cache,validate,tracks,rec
from common import REC,digest,timed,write
from reference import Dataset,contains,packed
from scores import Outcome
from report import table
from screen_bridge import get_hits
from screen_sparse import read_extra


def vacant(sp,calls):
    x,y = np.divmod(calls,len(sp))
    if np.any(sp[x]==sp[y]):
        raise ValueError("Invalid pairing")
    free = np.ones((len(sp),int(sp.max())+1),bool)
    free[x,sp[y]] = free[y,sp[x]] = False
    free[np.arange(len(sp)),sp] = False
    return free


def matrix(sp,pre,g,free,hits):
    # A candidate is ordered by gene ID, with direction retained separately.
    edges,weights = [],[]
    n = len(g)
    for query,target,score in hits:
        for start in range(0,len(query),1000000):
            a,b,w = (x[start:start+1000000] for x in (query,target,score))
            use = (free[a,sp[b]]&free[b,sp[a]]&((pre[a]==pre[b])|(g[a]==g[b])))
            edges.append(packed(a[use],b[use],n)*2+(a[use]>b[use]))
            weights.append(w[use])
    keys,ix = np.unique(np.concatenate(edges),return_inverse=True)
    data = np.full(len(keys),-np.inf)
    np.maximum.at(data,ix,np.concatenate(weights))
    if not np.isfinite(data).all() or np.any(data<=0):
        raise ValueError("Invalid HMM weights")
    ids,loc = np.unique(keys//2,return_inverse=True)
    scores = np.zeros((len(ids),2))
    scores[loc,keys%2] = data
    return ids,scores


def membership(sp,group,keys):
    a,b = np.divmod(keys,len(group))
    k = int(sp.max())+1
    common = (group[a].astype(np.int64)*k+np.minimum(sp[a],sp[b]))*k+np.maximum(sp[a],sp[b])
    return common


def blocks(sp,parent,keys,name):
    a,b = np.divmod(keys,len(sp))
    if np.any(parent[a]!=parent[b]):
        raise ValueError("Mixed origins")
    k = membership(sp,parent,keys)
    _,count = np.unique(k,return_counts=True)
    rows = []
    for label,where in (("all",count>0),("single",count==1),("small",(count>1)&(count<=16)),
                         ("medium",(count>16)&(count<=256)),("large",count>256)):
        n = count[where]
        rows.append(dict(scope=name,kind=label,blocks=len(n),edges=int(n.sum()),
                         maximum=int(n.max(initial=0))))
    return rows


def match(keys,sp):
    """Maximum-cardinality per species pair, allowing an unfilled slot."""
    if not len(keys):
        return np.zeros(0,bool)
    a,b = np.divmod(keys,len(sp))
    small = sp[a]<sp[b]
    x,y = np.where(small,a,b),np.where(small,b,a)
    if np.any(sp[x]==sp[y]) or len(np.unique(keys))!=len(keys):
        raise ValueError("Not a simple cross-species graph")
    radix = int(sp.max())+1
    _,i = np.unique(x*radix+sp[y],return_inverse=True)
    _,j = np.unique(y*radix+sp[x],return_inverse=True)
    graph = csr_matrix((np.ones(len(i),np.int8),(i,j)))
    select = maximum_bipartite_matching(graph,perm_type="column")
    keep = select[i]==j
    if keep.sum()!=np.count_nonzero(select>=0):
        raise ValueError("Matching count mismatch")
    return keep


def evaluate(r,before,sp,pre,g,unoccupied,keys,weights,mutual):
    miss = np.flatnonzero(r.eligible&r.positive&~before.pred)
    target = r.keys[miss]
    a,b = np.divmod(target,len(g))
    same = g[a]==g[b]
    source = pre[a]==pre[b]
    empty = unoccupied[a,sp[b]]&unoccupied[b,sp[a]]
    alone = np.bincount(g)[g]==1
    isolated = alone[a]&alone[b]
    scopes = (("all",np.ones(len(a),bool)),("inside",same),("free",source&isolated),
              ("rest",source&~same&~isolated),("available",same|source))
    direct = contains(keys,target)
    both = contains(keys[(weights>0).all(axis=1)],target)
    reciprocal = contains(mutual,target)
    if np.any(direct&~(empty&(same|source))) or np.any(reciprocal&~both):
        raise ValueError("Inconsistent admission")
    for scope,selected in scopes:
        for channel,use in (("vacant",empty),("direct",direct),("bilateral",both),("reciprocal",reciprocal)):
            loc = np.flatnonzero(selected&use)
            keep = np.zeros(len(loc),bool)
            # Independent family maxima are an upper bound even if different
            # reference families ever share prediction slots.
            for i in np.unique(r.fi[miss[loc]]):
                part = np.flatnonzero(r.fi[miss[loc]]==i)
                keep[part] = match(target[loc[part]],sp)
            improved = before.pred.copy()
            improved[miss[loc[keep]]] = True
            result = Outcome(r,pred=improved,fp=before.fp)
            yield dict(endpoint=r.name,scope=scope,channel=channel,total=before.summary["fn"],
                       eligible=len(miss),in_scope=int(selected.sum()),vacant=int((selected&empty).sum()),
                       offered=len(loc),independent=int(keep.sum()),baseline_f1=before.score[2],
                       upper_f1=result.score[2],upper_delta=result.score[2]-before.score[2])


def run(name,dest):
    validate()
    dest.mkdir()
    clock = {}
    with timed(clock,"inputs"):
        dataset = Input(name)
        sp,pre = dataset.sp,dataset.pre
        d = Dataset(name)
        cfg = cache(d,"R135","phy")
        prior = cache(d,"R201","prior")
        h = Leaders(*(prior[k] for k in ("offset","target","score","runner")))
        c,g = cfg["keys"],cfg["groups"]
        hits = read_extra(d,"R053")
        sources = get_hits(d),tuple(hits[k] for k in ("x","y","score"))
    with timed(clock,"candidates"):
        free = vacant(sp,c)
        keys,weights = matrix(sp,pre,g,free,sources)
        x,y = np.divmod(keys,len(g))
        report = []
        for scope,group in (("inside",g),("pre",pre)):
            report.extend(blocks(sp,group,keys[group[x]==group[y]],scope))
        np.savez_compressed(dest/"eligible.npz",keys=keys,weights=weights)
        table(dest/"blocks.tsv",report)
    with timed(clock,"bounds"):
        gap = tracks(sp,h)
        a = np.repeat(np.arange(len(sp),dtype=np.int32),np.diff(h.offsets))
        b = h.target
        use = (a<b)&(gap>0)&free[a,sp[b]]&free[b,sp[a]]&((g[a]==g[b])|(pre[a]==pre[b]))
        mutual = np.sort(packed(a[use],b[use],len(sp)))
        if not np.all(contains(keys[(weights>0).all(axis=1)],mutual)):
            raise ValueError("Unverified leader")
        results = []
        for ref in d.refs:
            results.extend(evaluate(ref,Outcome(ref,pairs=c),sp,pre,g,free,keys,weights,mutual))
        table(dest/"limits.tsv",results)
    write(dest/"verified.json",dict(dataset=name,job=os.environ["SLURM_JOB_ID"],clock=clock,
             code=digest(__file__),files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
