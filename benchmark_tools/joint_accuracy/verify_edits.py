"""Check whole-family assignments and recover the complete call set without a reference."""
from dataclasses import dataclass
import numpy as np

import ancestry_check as ancestry
from joint_effects import member


@dataclass
class Source:
    sp: np.ndarray
    group: np.ndarray
    families: np.ndarray
    pairs: object = None
    guide: tuple = ()

    @property
    def phy(self):
        return self.pairs is not None


def compact(labels):
    return np.unique(labels,return_inverse=True)[1].astype(np.int32)


def counts_by_family(genes,sp):
    totals = np.bincount(genes)
    taxa = int(sp.max())+1
    key = genes.astype(np.int64)*taxa+sp
    sub,counts = np.unique(key,return_counts=True)
    internal = np.zeros_like(totals)
    np.add.at(internal,sub//taxa,counts**2)
    return (totals**2-internal)//2


def protected(key,blocks):
    by_id = np.empty(int(key.max())+1,np.int32)
    by_id[key] = blocks
    if np.any(by_id[key]!=blocks):
        raise ValueError("Split original root or source family")


def sorted_ids(values,n):
    if (values.ndim!=1 or values.dtype!=np.int64 or (values[1:]<=values[:-1]).any() or
            len(values) and (values[0]<0 or values[-1]>=n*n)):
        raise ValueError("Not a sorted set of pair identifiers")


def within(keys,g,sp):
    n = len(g)
    sorted_ids(keys,n)
    for i in range(0,len(keys),200000):
        x,y = np.divmod(keys[i:i+200000],n)
        if np.any((x>=y)|(sp[x]==sp[y])|(g[x]!=g[y])):
            raise ValueError("Invalid cross-group or species pair")


def scope(before,data,limit):
    g,sp = before.group,before.sp
    n = len(g)
    new = data["group"]
    label,mask = data["scope"],data["eligible"]
    for values,ceil in ((g,n),(sp,n),(new,2*n),(before.families,n),(label,n)):
        if (values.shape!=(n,) or values.dtype.kind!="i" or not n or
                np.min(values)<0 or np.max(values)>=ceil):
            raise ValueError("Invalid membership index")
    if not np.array_equal(data["prior_group"],g) or not np.array_equal(data["sp"],sp):
        raise ValueError("Different source indexing")
    if before.phy:
        if (len(before.guide)!=2 or not np.array_equal(data["left"],before.guide[0])
                or not np.array_equal(data["right"],before.guide[1])):
            raise ValueError("Different guide")
        within(before.pairs,g,sp)
    elif before.guide or "left" in data or "right" in data:
        raise ValueError("Unexpected phylogenetic evidence")
    protected(g,label)
    protected(before.families,label)
    size = np.bincount(label)
    cross = counts_by_family(label,sp)
    if ((size==0).any() or mask.dtype!=np.bool_ or
            not np.array_equal((size<=limit)&(cross>0),mask)):
        raise ValueError("Changed eligible scopes")
    return np.where(mask,cross,0)


def interactions(before,data,expected):
    x,y,events = data["x"],data["y"],data["events"]
    label = data["scope"]
    n = len(label)
    count = int(expected.sum())
    g,sp = before.group,before.sp
    p,called = data["probability"],data["called"]
    if (any(a.shape!=(count,) for a in (x,y,events,called,p)) or
            any(v.dtype.kind!="i" for v in (x,y,events)) or called.dtype!=np.bool_
            or p.dtype.kind!="f" or not np.isfinite(p).all() or np.any((p<0)|(p>1))
            or np.any((x<0)|(y>=n)|(x>=y)) or np.any(events<-2)):
        raise ValueError("Changed interaction record")
    if np.any((label[x]!=label[y])|(sp[x]==sp[y])):
        raise ValueError("Unreachable pair")
    # Cardinality plus strict order proves coverage, without an all-by-all table.
    block = label[x]
    indices = x.astype(np.int64)*n+y
    if (not np.array_equal(np.bincount(block,minlength=len(expected)),expected)
            or np.any(block[1:]<block[:-1])
            or np.any((block[1:]==block[:-1])&(indices[1:]<=indices[:-1]))):
        raise ValueError("Noncanonical or missing comparison")
    prior = member(indices,before.pairs) if before.phy else g[x]==g[y]
    after = np.where(events==-2,prior,events>=0)
    if (not np.array_equal(called,prior) or
            not np.array_equal(data["added"],np.sort(indices[after&~prior])) or
            not np.array_equal(data["dropped"],np.sort(indices[prior&~after]))):
        raise ValueError("Edited calls disagree")
    return prior,after


def assignments(before,data,expected,prior,after):
    g,sp = before.group,before.sp
    n = len(g)
    x,y,events = data["x"],data["y"],data["events"]
    label,new = data["scope"],data["group"]
    edits = np.bincount(label[x[prior!=after]],minlength=len(expected))>0
    if (not np.array_equal(events!=-2,edits[label[x]]) or
            not np.array_equal(new[~edits[label]],g[~edits[label]])):
        raise ValueError("Incomplete or unacknowledged replacement")
    order = np.argsort(label,kind="stable")
    start = np.r_[0,np.bincount(label).cumsum()]
    offset = np.r_[0,expected.cumsum()]
    for k in np.flatnonzero(edits):
        m = order[start[k]:start[k+1]]
        subset = slice(offset[k],offset[k+1])
        if not np.isin(new[m],n+m).all():
            raise ValueError("Escaping group label")
        if before.phy:
            a,b = np.searchsorted(m,x[subset]),np.searchsorted(m,y[subset])
            ancestry.witness(sp[m],before.guide,a,b,events[subset],new[m])
    if not before.phy:
        if np.any(events>0) or not np.array_equal(after,new[x]==new[y]):
            raise ValueError("Unexpected Seq event or non-transitive assignment")
    return edits


def result(before,data,limit=200):
    """Do not form giant co-membership cliques to verify that outside calls are unchanged."""
    expected = scope(before,data,limit)
    prior,after = interactions(before,data,expected)
    edits = assignments(before,data,expected,prior,after)
    g,sp = before.group,before.sp
    new = compact(data["group"])
    add,drop = data["added"],data["dropped"]
    sorted_ids(add,len(g))
    sorted_ids(drop,len(g))
    if before.phy:
        old_calls = len(before.pairs)
        retained = np.setdiff1d(before.pairs,drop,assume_unique=True)
        pairs = np.sort(np.concatenate((retained,add)))
        within(pairs,new,sp)
        calls = len(pairs)
    else:
        pairs = None
        old_calls = int(counts_by_family(g,sp).sum())
        calls = int(counts_by_family(new,sp).sum())
    if calls!=old_calls+len(add)-len(drop):
        raise ValueError("Pair accounting error")
    label,ok = data["scope"],data["eligible"]
    active = ok[label]
    summary = dict(genes=len(g),eligible_genes=int(active.sum()),replaced_genes=int(edits[label].sum()),
        old_roots=len(np.unique(g)),eligible_roots=len(np.unique(g[active])),new_roots=int(new.max())+1,
        scopes=len(ok),eligible_scopes=int(ok.sum()),replaced=int(edits.sum()),interactions=len(prior),
        original=old_calls,eligible_calls=int(prior.sum()),proposed=calls,added=len(add),dropped=len(drop))
    return new,pairs,summary
