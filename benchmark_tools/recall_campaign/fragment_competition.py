"""R470. Multi-protein verification of a proposed missing clade with competing candidates.

Support requires a two-direction HMM match and a margin over every observed
alternative family for the corresponding taxon, not over copies in the same
partner. Independently check agreement about taxa outside both fragments.
"""
import numpy as np
from numba import njit

from widen_fragments import links
from family_space import edge_keys
from join_support import lookup
from scope import composition
import spaced_bridge as match
from lineage_bridge import BASES


@njit(cache=True)
def update(best,rival,owner,local,g,sp,x,y,s):
    for i in range(len(x)):
        a,b = x[i],y[i]
        j = local[a]
        if j<0 or sp[a]==sp[b]:
            continue
        t = sp[b]
        u = g[b]
        v = s[i]
        if v>best[j,t]:
            if u!=owner[j,t]:
                rival[j,t] = best[j,t]
                owner[j,t] = u
            best[j,t] = v
        elif u!=owner[j,t] and v>rival[j,t]:
            rival[j,t] = v


@njit(cache=True)
def evidence(best,rival,owner,local,g,sp,masks,x,y,p,q):
    # A third taxon counts only when it lies outside the proposed union
    # and both choices are clearly preferred to alternatives.
    votes = np.zeros((len(x),2),np.int32)
    margin = np.empty(len(x),np.float64)
    for i in range(len(x)):
        a,b = x[i],y[i]
        sa,sb = sp[a],sp[b]
        u,v = local[a],local[b]
        if u<0 or v<0 or p[i]<=0 or q[i]<=0:
            margin[i] = -1.
            continue
        s1 = rival[u,sb] if owner[u,sb]==g[b] else best[u,sb]
        s2 = rival[v,sa] if owner[v,sa]==g[a] else best[v,sa]
        margin[i] = 1.-max(s1/p[i],s2/q[i])
        if margin[i]<=0:
            continue
        for t in range(best.shape[1]):
            cover = masks[g[a],t//64]|masks[g[b],t//64]
            if (cover & (np.uint64(1)<<np.uint64(t%64))) or owner[u,t]<0 or owner[v,t]<0:
                continue
            if rival[u,t]>.85*best[u,t] or rival[v,t]>.85*best[v,t]:
                continue
            votes[i,0 if owner[u,t]==owner[v,t] else 1] += 1
    return margin,votes


def summarize(g,sp,k,x,y,margin,votes):
    n = len(g)
    anchor = edge_keys(g,x,y)
    block = np.searchsorted(k,anchor)
    if not np.array_equal(k[block],anchor):
        raise ValueError("Unrequested pair")
    links = np.r_[block,block]
    gene = np.r_[x,y]
    unique,loc = np.unique(links*n+gene,return_inverse=True)
    group = unique//n
    cover = np.zeros(len(unique))
    np.maximum.at(cover,loc,np.tile(margin,2))
    nt = int(sp.max())+1
    tax,inv = np.unique(group*nt+sp[unique%n],return_inverse=True)
    strongest = np.zeros(len(tax))
    np.maximum.at(strongest,inv,cover)
    counts = lambda select:np.bincount(group[select],minlength=len(k))
    maximum = np.zeros(len(k))
    np.maximum.at(maximum,block,margin)
    agree = np.zeros((len(k),2),np.int32)
    np.add.at(agree,block,votes)
    a,b = np.divmod(k,n)
    sizes = np.bincount(g)
    if not np.array_equal(np.bincount(group),sizes[a]+sizes[b]):
        raise ValueError("Missing copy")
    return dict(k=k,copies=sizes[a]+sizes[b],peak=maximum,
        absent=counts(cover<=0),weak=counts(cover<.15),
        missing_taxa=np.bincount(tax[strongest<=0]//nt,minlength=len(k)),
        conflict=agree[:,1],agreement=agree[:,0])


def extract(g,sp,f,hits,local_scores,band):
    k,keys = links(g,sp,f)
    n = len(g)
    x,y = np.divmod(keys,n)
    up,down = [lookup(local_scores,ids) for ids in (keys,y*n+x)]
    val = local_scores["score"+str(band)]
    e = local_scores["e"+str(band)]
    p,q = [np.where(e[t]<1.e-4,val[t],0.) for t in (up,down)]
    active = np.unique(np.r_[x,y])
    local = np.full(n,-1,np.int32)
    local[active] = np.arange(len(active))
    shape = (len(active),int(sp.max())+1)
    best = np.zeros(shape)
    rival = np.zeros(shape)
    owner = np.full(shape,-1,np.int32)
    # Only this mode's nominations enter the competition.
    for a,b,s in [*hits,(x,y,p),(y,x,q)]:
        update(best,rival,owner,local,g,sp,a,b,s)
    masks = composition(g,sp)[3]
    margin,votes = evidence(best,rival,owner,local,g,sp,masks,x,y,p,q)
    return summarize(g,sp,k,x,y,margin,votes)


def guards(z):
    tax = z["missing_taxa"]==0
    gene = z["absent"]==0
    strong = z["weak"]==0
    consistent = z["conflict"]==0
    majority = z["agreement"]>=z["conflict"]
    if np.any(gene&~tax) or np.any(strong&~gene):
        raise ValueError("Coverage not monotonic")
    return dict(taxa=tax,copies=gene,dominant=strong,
        congruent=(z["peak"]>=.15)&consistent,majority_taxa=tax&majority,
        consistent_taxa=tax&consistent,consistent_copies=gene&consistent,
        consistent_strong=strong&consistent)


def masks(f,z):
    for base,use,dual in match.policies(f):
        if base not in BASES:
            continue
        i = np.flatnonzero(use)
        loc = lookup({"keys":z["k"]},f["key"][i])
        for arm,keep in guards(z).items():
            accept = np.zeros(len(use),bool)
            take = keep[loc]
            accept[i[take]] = True
            yield base+":"+arm,accept,dual


def project(g,sp,f,z):
    sizes,_,_,bits = composition(g,sp)
    for label,accept,dual in masks(f,z):
        yield label,match.assemble(f,accept,dual,g,sizes,bits)
