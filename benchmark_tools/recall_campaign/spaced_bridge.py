"""R186. Assess disjoint, one-link-per-family additions nominated by new local segments."""
import numpy as np
from numba import njit

from bridge import unite
from family_space import edge_keys, between


@njit(cache=True)
def accumulate(sp,x,y,s,first,second,leader):
    for p in range(len(x)):
        a,b=x[p],y[p]
        tax=sp[b]
        if a==b:
            continue
        if first[a,tax]<s[p]:
            second[a,tax]=first[a,tax]
            first[a,tax]=s[p]
            leader[a,tax]=b
        elif leader[a,tax]!=b and second[a,tax]<s[p]:
            second[a,tax]=s[p]


def margins(sp, batches):
    # Previous searches are deduplicated before this call. A reverse-direction
    # nomination is stronger than absence, but an explicit rival is a veto.
    first=np.zeros((len(sp),int(sp.max())+1),float)
    second=np.zeros_like(first)
    leader=np.full(first.shape,-1,np.int32)
    for x,y,s in batches:
        accumulate(sp,x,y,s,first,second,leader)
    a,b,score=batches[-1]
    pa=sp[b]
    pb=sp[a]
    rev=leader[b,pb]
    top=(leader[a,pa]==b)&((rev==-1)|(rev==a))
    denominator=first[b,pb]
    gap=1.-np.maximum(second[a,pa]/score,np.divide(second[b,pb],denominator,
                         out=np.zeros(len(a)),where=denominator>0))
    return np.where(top,gap,-1.),rev==a


def features(sp,g,allowed,masks,sizes,lengths,hit,prior):
    a,b=hit["x"],hit["y"]
    x,y=g[a],g[b]
    use=(x!=y)&allowed[x]&allowed[y]&(sizes[x]+sizes[y]<=200)
    use&=~np.any(masks[x]&masks[y],axis=1)
    idx=np.flatnonzero(use)
    records={k:v[idx] for k,v in hit.items()}
    links=edge_keys(g,a[idx],b[idx])
    distinct,where=np.unique(links,return_inverse=True)
    old=np.zeros(len(distinct),np.int64)
    for q,t,_ in prior:
        old+=between(g,distinct,q,t)
    shorter=np.minimum(lengths[a[idx]],lengths[b[idx]])
    longer=np.maximum(lengths[a[idx]],lengths[b[idx]])
    records.update(key=links,old_hits=old[where],ratio=shorter/longer,
                   fraction=records["span"]/shorter,taxon=sp[a[idx]])
    return records


def policies(f):
    dominant=f["gap"]>=.15
    no_rival=f["gap"]>0.
    long=f["fraction"]>=.25
    strong=f["e"]<1e-10
    for length in (.5,.75):
        base=f["ratio"]>=length
        for novel in (False,True):
            pool=base&(f["old_hits"]==0) if novel else base
            for kind,initial,independent in (
                       ("all",base,False),("winner",no_rival,False),
                       ("dominant",dominant,False),("span",dominant&long,False),
                       ("strong",dominant&strong,False),("reciprocal",no_rival&f["reciprocal"],False),
                       ("dual",no_rival,True),("dual_strict",dominant,True),
                       ("dual_span",dominant&long,True)):
                yield f"{kind}_{length}_{'new' if novel else 'any'}",pool&initial,independent


def assemble(f,take,independent,g,sizes,masks):
    active=np.flatnonzero(take)
    if not len(active):
        return g,np.zeros(len(g),bool),0,0
    i=active[np.argsort(f["key"][active],kind="stable")]
    keys,at=np.unique(f["key"][i],return_index=True)
    a,b=np.divmod(keys,len(g))
    votes=f["score"][i]*(1.+np.maximum(0.,f["gap"][i]))*(1.+f["reciprocal"][i])
    w=np.add.reduceat(votes,at)/np.sqrt(sizes[a]*sizes[b])
    if independent:
        taxa=f["taxon"][i]
        keep=np.minimum.reduceat(taxa,at)!=np.maximum.reduceat(taxa,at)
        a,b,w=a[keep],b[keep],w[keep]
    order=np.lexsort((b,a,-w))
    roots,changed,n=unite(a[order],b[order],sizes,masks,True,None,None,200)
    union=roots[g]
    count=int(np.count_nonzero(roots!=np.arange(len(roots))))
    if np.count_nonzero(changed)!=2*count:
        raise ValueError("Not a matching")
    return union,changed[g],int(n),count
