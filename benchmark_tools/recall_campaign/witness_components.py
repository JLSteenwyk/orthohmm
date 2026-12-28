"""R953. Use direct evidence to support or reject an entire connected packet."""
import numpy as np

from donor_pruning import regions
from donor_check import union


LOCK = "a5483da72bbc3f887856c14d2ac78278cd2c364dec1fc20a92f99c51d53680cb"
SOURCES = ("direct","clear","one","quartet")
RULES = tuple(action+"_"+k for action in ("any","span") for k in SOURCES)


def numbered(values):
    return np.unique(values,return_inverse=True)[1].reshape(-1)


def partition(g,edges):
    first = regions(g,edges)
    second = union(g,edges[::-1])
    if not np.array_equal(numbered(second),first):
        raise ValueError("Component algorithms disagree")
    return first


def owners(x,y,idx,labels,k):
    if np.any(labels[x]!=labels[y]):
        raise ValueError("Edge crosses packet owner")
    low = np.full(k,len(labels),np.int64)
    high = np.full(k,-1,np.int64)
    np.minimum.at(low,idx,labels[x])
    np.maximum.at(high,idx,labels[y])
    if not np.array_equal(low,high):
        raise ValueError("Not a coarsening")
    return numbered(low)


def screen(a,added,support):
    """Assign each addition to its component. No benchmark labels or protein names."""
    n = len(a.groups)
    if set(support)!=set(SOURCES):
        raise ValueError("Incomplete witness series")
    x,y = np.divmod(added,n)
    if (np.any(x>=y) or np.any(x<0) or np.any(added[1:]<=added[:-1])
            or np.intersect1d(added,a.pairs).size):
        raise ValueError("Invalid addition")
    old = partition(np.arange(n),a.pairs)
    final = partition(old,added)
    mixed = partition(a.groups,added)
    idx = numbered(final[x])
    k = len(np.unique(idx))
    owner = owners(x,y,idx,mixed,k)
    if not np.array_equal(np.arange(k),owners(x,y,idx,final,k)):
        raise ValueError("Invalid pair partition")
    bits = np.zeros(k,np.uint8)
    counts = []
    previous = np.ones(len(added),bool)
    for bit,label in enumerate(SOURCES):
        selected = np.isin(added,support[label])
        if np.any(selected & ~previous):
            raise ValueError("Non-nested contacts")
        previous = selected
        pairs = added[selected]
        sub = regions(old,pairs)
        m = np.bincount(idx[selected],minlength=k)
        yes = m>0
        span = yes.copy()
        span[idx[sub[x]!=sub[y]]] = False
        # Independently contract earlier components in reverse edge order.
        # Check the range across *all* endpoints, not just connected pairs.
        other = union(old,pairs[::-1])
        lo,hi = np.full(k,n,np.int64),np.full(k,-1,np.int64)
        for end in (x,y):
            np.minimum.at(lo,idx,other[end])
            np.maximum.at(hi,idx,other[end])
        used = np.zeros(k,bool)
        used[idx[np.searchsorted(added,np.intersect1d(added,support[label]))]]=True
        if not np.array_equal(used,yes) or not np.array_equal(used & (lo==hi),span):
            raise ValueError("Witness decisions disagree")
        bits[yes] |= 1<<bit
        bits[span] |= 1<<(bit+4)
        counts.append(m)
    return idx,owner,bits,np.stack(counts,axis=1)


def products(added,idx,bits):
    for bit,key in enumerate(RULES):
        take = (bits & (1<<bit))!=0
        yield key,take,added[take[idx]]
