"""R279. Opportunity for an extra lineage nested strictly within an existing one."""
import os
import sys

from numba import njit
import numpy as np

from common import REC,digest,timed,write
from flow_capacity import ceiling
from graft import locations
from reference import Dataset,contains
from report import table
from scope import composition
from scores import Outcome
from screen_bridge import get_hits
from screen_combine import cache
from screen_graft import mapping
from stress_cli import validate


@njit(cache=True)
def _roles(i,j,g,sp,size,masks,loc,lca):
    """Orient the deeper ancestral lineage first, excluding unresolved overlap."""
    a,b = g[i],g[j]
    if a==b or loc[a]==loc[b] or size[a]+size[b]>300:
        return 0
    source = lca[loc[a],loc[b]]
    if source==loc[a]:
        anchor,child,sense = i,b,1
    elif source==loc[b]:
        anchor,child,sense = j,a,-1
    else:
        return 0
    if lca[sp[anchor],loc[child]]!=loc[child]:
        return 0
    for u in range(masks.shape[1]):
        if masks[a,u]&masks[b,u]:
            return sense
    return 0


@njit(cache=True)
def select_hits(g,sp,size,masks,loc,lca,q,t,s):
    roles = np.empty(len(q),np.int8)
    high = np.zeros(len(g),np.float64)
    for k in range(len(q)):
        i,j = q[k],t[k]
        roles[k] = _roles(i,j,g,sp,size,masks,loc,lca)
        if g[i]!=g[j] and s[k]>high[i]:
            high[i] = s[k]
    return roles,high


def local(g,sp,traits,lca,hits):
    size,taxa,high,masks,loc = traits
    q,t,s = hits
    labels,best = select_hits(g,sp,size,masks,loc,lca,q,t,s)
    idx = np.flatnonzero(labels)
    forward = labels[idx]==1
    x,y = np.where(forward,q[idx],t[idx]),np.where(forward,t[idx],q[idx])
    code = g[x].astype(np.int64)*len(size)+g[y]
    order = np.argsort(code,kind="stable")
    keys,starts = np.unique(code[order],return_index=True)
    direct,reverse = forward[order],~forward[order]
    clear = s[idx[order]]==best[q[idx[order]]]
    def mutual(mask):
        return np.logical_or.reduceat(direct&mask,starts)&np.logical_or.reduceat(reverse&mask,starts)
    return dict(keys=keys,reciprocal=mutual(True),preferred=mutual(clear),
                offset=np.r_[starts,len(idx)],rows=idx[order],direct=direct,preferred_hit=clear)


def traits(g,sp,lca):
    a = composition(g,sp)
    return (*a,locations(g,sp,len(a[0]),lca))


def reachable(x,y,g,sp,info,lca,pairs,link):
    size,taxa,high,masks,loc = info
    a,b = g[x],g[y]
    active = (a!=b)&np.any(masks[a]&masks[b],axis=1)
    same = loc[a]==loc[b]
    first = loc[a]>loc[b]  # LCA table is in postorder
    parent,child = np.where(first,a,b),np.where(first,b,a)
    anchor = np.where(first,x,y)
    nested = active&~same
    if np.any(nested&(lca[loc[parent],loc[child]]!=loc[parent])):
        raise ValueError("LCA not in postorder")
    external = lca[sp[anchor],loc[child]]!=loc[child]
    yield "shared_lca",active&same
    yield "nested",nested
    yield "external",nested&external
    permitted = nested&(size[parent]+size[child]<=300)
    if pairs:
        permitted &= external
    yield "admissible",permitted
    code = parent.astype(np.int64)*len(size)+child
    for key in ("all","reciprocal","preferred"):
        known = link["keys"] if key=="all" else link["keys"][link[key]]
        yield key,permitted&contains(known,code)


def run(d,dest):
    validate()
    dest.mkdir()
    clock = {}
    with timed(clock,"source"):
        src = cache(d,"R135","phy")
        g = src["groups"]
        lca = mapping(d)
        info = traits(g,d.sp,lca)
        hits = get_hits(d)
    with timed(clock,"within"):
        link = local(g,d.sp,info,lca,hits)
        np.savez_compressed(dest/"local.npz",**link)
        table(dest/"counts.tsv",[dict(genes=len(g),hits=len(hits[0]),eligible=len(link["rows"]),
            alternatives=len(link["keys"]),reciprocal=int(link["reciprocal"].sum()),
            preferred=int(link["preferred"].sum()))])
    with timed(clock,"projections"):
        data = []
        for r in d.refs:
            prior = Outcome(r,pairs=src["keys"]) if r.qfo else Outcome(r,groups=g)
            masks = reachable(r.x,r.y,g,d.sp,info,lca,r.qfo,link)
            for name,bits in masks:
                data.append(dict(endpoint=r.name,scope=name,fn=prior.summary["fn"],**ceiling(r,prior,bits)))
        table(dest/"limits.tsv",data)
    write(dest/"verified.json",dict(dataset=d.name,job=os.environ["SLURM_JOB_ID"],clock=clock,
        source=digest(__file__),files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(Dataset(sys.argv[1]),REC/"results"/sys.argv[2])
