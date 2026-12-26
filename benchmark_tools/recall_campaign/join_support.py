"""R191-192. Require HMM support for the copies actually added by an intact join."""
import numpy as np
from numba import njit

from family_space import edge_keys


@njit(cache=True)
def components(n,x,y,take):
    parent=np.arange(n)
    for m in range(len(x)):
        if not take[m]:
            continue
        a,b=x[m],y[m]
        while parent[a]!=a:
            a=parent[a]
        while parent[b]!=b:
            b=parent[b]
        parent[max(a,b)]=min(a,b)
    # Parent IDs decrease, so a single ascending pass reaches each root.
    for i in range(n):
        parent[i]=parent[parent[i]]
    return parent


def lookup(evidence,keys):
    source=evidence["keys"]
    i=np.searchsorted(source,keys)
    if np.any(i==len(source)) or not np.array_equal(source[i],keys):
        raise ValueError("Missing HMM evidence")
    return i


def features(g,sp,info,extra,evidence):
    n=len(g)
    x,y=np.divmod(extra,n)
    xy=lookup(evidence,extra)
    yx=lookup(evidence,y*n+x)
    e=evidence["evalue"]
    support=np.maximum(e[xy],e[yx])<1e-4
    score=evidence["score"]
    s=np.where(support,np.minimum(score[xy],score[yx]),0.)
    keys,bridge=np.unique(edge_keys(g,x,y),return_inverse=True)
    if (not np.array_equal(keys,info["a"]*n+info["b"]) or
            not np.array_equal(np.bincount(bridge),info["n"])):
        raise ValueError("Inconsistent bridge labels")
    # A proposed matching uses each gene in only one join. Keep the strongest
    # reciprocal witness per copy, relative to the best link for that taxon.
    genes,local=np.unique(np.r_[x,y],return_inverse=True)
    left,right=np.split(local,2)
    index=np.full(len(genes),-1,np.int64)
    index[left]=bridge
    index[right]=bridge
    if np.any(index[left]!=bridge) or np.any(index[right]!=bridge):
        raise ValueError("Reused fragment")
    best=np.zeros(len(genes))
    np.maximum.at(best,left,s)
    np.maximum.at(best,right,s)
    _,tax,count=np.unique(index*(int(sp.max())+1)+sp[genes],return_counts=True,return_inverse=True)
    maximum=np.zeros(len(count))
    np.maximum.at(maximum,tax,best)
    high=maximum[tax]
    repeated=count[tax]>1
    connected=components(len(genes),left,right,support)
    def freq(mask):
        return np.bincount(index[mask],minlength=len(keys))
    return dict(supported=np.bincount(bridge[support],minlength=len(keys)),
        components=freq(connected==np.arange(len(genes))),missing=freq(best<=0),
        missing_taxon=freq(high<=0),hidden=freq(repeated&(best<=0)),
        unbalanced=freq(repeated&((best<=0)|(best<.5*high))),
        incomplete=np.bincount(bridge[~support&(repeated[left]|repeated[right])],minlength=len(keys)))


def policies(f):
    any_support=f["supported"]>0
    covered=f["missing"]==0
    balanced=f["unbalanced"]==0
    connected=f["components"]==1
    species=f["missing_taxon"]==0
    copies=f["hidden"]==0
    return dict(original=np.ones(len(covered),bool),reciprocal=any_support,
            complete=f["supported"]==f["n"],all_genes=covered,all_taxa=species,
            copies=any_support&copies,balanced=any_support&balanced,
            complete_copies=any_support&(f["incomplete"]==0),connected=connected,
            connected_balance=connected&balanced,taxa_copies=species&copies,genes_balance=covered&balanced)
