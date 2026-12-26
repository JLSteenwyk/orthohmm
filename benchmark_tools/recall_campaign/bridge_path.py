"""Selective extension across matched roots without transitively closing all memberships."""
import numpy as np
from numba import njit

from orthohmm import recovery_evidence as rec
from family_space import edge_keys
from join_support import lookup
from reference import contains, packed

PATHS = ("direct","both_sides","one_side","rectangle")
ANCHORS = ("signal","competitive")
COVER = ("any","taxa","genes")


def extensions(left, right, direct):
    via_left = left@direct
    via_right = direct@right
    tilted = direct|via_left|via_right
    return np.stack((direct,direct|(via_left&via_right),tilted,tilted|(via_left@right)))


@njit(cache=True)
def unbeaten(genes,other,sp,hits,values):
    ok = np.ones(len(genes),np.bool_)
    for k in range(len(genes)):
        i = rec._find(sp,hits,genes[k],sp[other[k]])
        ok[k] = i<0 or values[k]>=hits.score[i]
    return ok


def markers(g,sp,h,keys,z):
    x,y = np.divmod(keys,len(g))
    i = lookup(z,keys)
    j = lookup(z,y*len(g)+x)
    signal = (z["evalue"][i]<1e-4)&(z["evalue"][j]<1e-4)
    good = unbeaten(x,y,sp,h,z["score"][i])&unbeaten(y,x,sp,h,z["score"][j])
    return np.stack((signal,signal&good))


def internal(genes,prior,n):
    # Native, not transitive calls. No diagonal reflexive relationships.
    return contains(prior,packed(genes[:,None],genes[None,:],n))&~np.eye(len(genes),dtype=bool)


def project(g,sp,prior,info,keys,anchors):
    n = len(g)
    x,y = np.divmod(keys,n)
    if (np.any(np.diff(keys)<=0) or np.any(sp[x]==sp[y]) or np.any(x>=y)
            or np.any(g[x]==g[y]) or np.any(contains(prior,keys))):
        raise ValueError("Unexpected cross-pair set")
    a,b = info["a"],info["b"]
    groups,ids,counts = np.unique(edge_keys(g,x,y),return_inverse=True,return_counts=True)
    if (not np.array_equal(groups,a*n+b) or not np.array_equal(counts,info["n"])
            or len(np.unique(np.r_[a,b]))!=2*len(a)):
        raise ValueError("Not a matching")
    size = np.bincount(g)
    if not np.array_equal(counts,size[a]*size[b]):
        raise ValueError("Incomplete product")
    u,v = np.where(g[x]<g[y],x,y),np.where(g[x]<g[y],y,x)
    order = np.lexsort((v,u,ids))
    starts = np.r_[0,np.cumsum(counts)]
    predictions = np.zeros((len(ANCHORS),len(PATHS),len(keys)),bool)
    accepted = np.zeros((len(ANCHORS),len(PATHS),len(COVER),len(a)),bool)
    for k,(first,last) in enumerate(zip(starts[:-1],starts[1:],strict=True)):
        block = order[first:last]
        shape = (size[a[k]],size[b[k]])
        p,q = u[block].reshape(shape)[:,0],v[block].reshape(shape)[0]
        left,right = internal(p,prior,n),internal(q,prior,n)
        for j,evidence in enumerate(anchors):
            z = extensions(left,right,evidence[block].reshape(shape))
            predictions[j][:,block] = z.reshape(len(PATHS),-1)
            marked = np.column_stack((z.any(axis=2),z.any(axis=1)))
            taxa = sp[np.r_[p,q]]
            ix = np.argsort(taxa)
            begin = np.unique(taxa[ix],return_index=True)[1]
            accepted[j,:,0,k] = marked.any(axis=1)
            accepted[j,:,1,k] = np.logical_or.reduceat(marked[:,ix],begin,axis=1).all(axis=1)
            accepted[j,:,2,k] = marked.all(axis=1)
    if np.any(predictions[1]&~predictions[0]) or np.any(accepted[:,:,1:]&~accepted[:,:,:-1]):
        raise ValueError("Support rules not nested")
    return predictions,accepted,ids


def policies(base,g,sp,calls,h,info,pairs,z):
    pairs = np.sort(pairs)
    keep = np.ones(len(info["a"]),bool)
    yield base+":original",keep,pairs
    predictions,accepted,ids = project(g,sp,calls,info,pairs,markers(g,sp,h,pairs,z))
    for j,kind in enumerate(ANCHORS):
        for k,geometry in enumerate(PATHS):
            for c,rule in enumerate(COVER):
                use = accepted[j,k,c]
                yield ":".join((base,kind,geometry,rule)),use,pairs[use[ids]&predictions[j,k]]
