"""R933. Two-copy exchange from cycle-consistent reciprocal matches, no guide."""
from collections import Counter,defaultdict

import numpy as np
from numba import njit

from path_quartets import strongest


LOCK = "aea6229aab00da9d68b25ee56ace0373c0d9e4359417ea442babc0c966376c1d"
RULES = ("exchange","split","both","one","connected")
PRIMARY = "exchange"


def connectivity(vertices,counts,minimum):
    """0 disconnected, 1 connected through a cut vertex, 2 remains connected."""
    adj = {k:set() for k in vertices}
    for (a,b),n in counts.items():
        if n>=minimum:
            adj[a].add(b)
            adj[b].add(a)
    first = next(iter(vertices))
    def span(root,exclude=None):
        visited,stack = {root},[root]
        while stack:
            for other in adj[stack.pop()]:
                if other not in visited and other!=exclude:
                    visited.add(other)
                    stack.append(other)
        return len(visited)
    if span(first)<len(vertices):
        return 0
    if any(len(v)<2 for v in adj.values()):
        return 1
    for removed in vertices:
        if span(next(iter(adj[removed])),removed)<len(vertices)-1:
            return 1
    return 2


def assignment(by_species,edges):
    """Solve equal-track and opposite-track constraints, up to global swap."""
    graph = defaultdict(list)
    double = {t for t,genes in by_species.items() if len(genes)==2}
    sp = {x:k for k,genes in by_species.items() for x in genes}
    if len(double)<3 or any(len(v)>2 for v in by_species.values()):
        raise ValueError("Not a two-copy context")
    matched,anchored = Counter(),Counter()
    for t in double:
        a,b = by_species[t]
        graph[a].append((b,1))
        graph[b].append((a,1))
    for a,b in edges:
        s,t = sp[a],sp[b]
        if s==t:
            raise ValueError("Within-species match")
        graph[a].append((b,0))
        graph[b].append((a,0))
        if s in double and t in double:
            matched[min(s,t),max(s,t)]+=1
        elif s in double or t in double:
            anchored[t if s in double else s]+=1
    if len(anchored)+len(double)!=len(by_species):
        return "unsupported",0,[]
    one = connectivity(double,matched,1)
    if not one:
        return "disconnected",0,[]
    color = {min(sp):0}
    stack = list(color)
    while stack:
        a = stack.pop()
        for b,opposite in graph[a]:
            value = color[a]^opposite
            if b not in color:
                color[b]=value
                stack.append(b)
            elif color[b]!=value:
                return "contradiction",0,[]
    if len(color)!=len(sp):
        raise ValueError("Incomplete two-track solution")
    first = sorted(x for x,v in color.items() if not v)
    if one<2 or min(anchored.values(),default=2)<2:
        return "connected",1,first
    if connectivity(double,matched,2)<2:
        return "one",2,first
    return "exchange",3,first


@njit
def contacts(top,m):
    n,k = top.shape
    keys = np.empty(m,np.int64)
    j = 0
    for x in range(n):
        for t in range(k):
            y=top[x,t]
            if y>x:
                if j>=m:
                    raise ValueError("Contact budget")
                keys[j]=x*n+y
                j+=1
    if j!=m:
        raise ValueError("Contact count")
    return keys


@njit
def contexts(sp,g,width,keys):
    n = len(g)
    hist = np.zeros((width,int(sp.max())+1),np.int32)
    for i in range(n):
        hist[g[i],sp[i]]+=1
    keep = np.zeros(len(keys),np.bool_)
    for j in range(len(keys)):
        a,b = keys[j]//n,keys[j]%n
        m = 0
        for t in range(hist.shape[1]):
            count = hist[a,t]
            if a!=b:
                count+=hist[b,t]
            if count>2:
                break
            if count==2:
                m+=1
        else:
            keep[j]=m>=3
    return keys[keep]


def describe(groups,sp,pairs):
    """Export all two-copy contexts, not just choices that won matching."""
    n = len(groups)
    x,y = np.divmod(pairs,n)
    a,b = groups[x],groups[y]
    code = np.minimum(a,b).astype(np.int64)*n+np.maximum(a,b)
    order = np.argsort(code,kind="stable")
    index,counts = np.unique(code[order],return_counts=True)
    positions = np.r_[0,np.cumsum(counts)]
    def links(k):
        i = np.searchsorted(index,k)
        if i==len(index) or index[i]!=k:
            return []
        z = order[positions[i]:positions[i+1]]
        return list(zip(x[z].tolist(),y[z].tolist()))
    width = int(groups.max())+1
    off = np.r_[0,np.bincount(groups).cumsum()]
    by = np.argsort(groups,kind="stable")
    # Include within-group shapes even when no internal reciprocal edge exists.
    all_keys = np.union1d(index,np.unique(groups).astype(np.int64)*(n+1))
    cases = contexts(sp,groups,width,all_keys)
    audits = {"exchange":Counter(),"split":Counter()}
    track = []
    offsets = [0]
    stats = []
    for k in cases.tolist():
        i,j = divmod(k,n)
        kind = "split" if i==j else "exchange"
        cross = links(k)
        edges = cross if i==j else cross+links(i*(n+1))+links(j*(n+1))
        taxa = defaultdict(list)
        for label in ((i,) if i==j else (i,j)):
            genes = by[off[label]:off[label+1]]
            for t,v in zip(sp[genes].tolist(),genes.tolist(),strict=True):
                taxa[t].append(v)
        reason,level,chosen = assignment(taxa,edges)
        track.extend(chosen)
        offsets.append(len(track))
        stats.append((level,0 if i==j else len(cross)))
        audits[kind][reason]+=1
    data = dict(context=cases,decisions=np.asarray(stats,np.int64).reshape(-1,2),
                offsets=np.array(offsets,np.int64),first=np.array(track,np.int32))
    notes = {}
    for kind,tally in audits.items():
        for key in ("unsupported","contradiction","disconnected","connected","one","exchange"):
            notes[kind+"_"+key] = tally[key]
    return data,dict(nominated=int((index//n!=index%n).sum()),contexts=len(cases),**notes)


def picks(n,context,decisions):
    a,b = np.divmod(context,n)
    level,merit = decisions.T
    split = (a==b)&(level==3)
    for label,cut in zip(RULES,(3,3,3,2,1),strict=True):
        take = np.zeros(len(context),bool)
        if label!="split":
            eligible = (a!=b)&(level>=cut)
            take[eligible]=strongest(n,context[eligible],merit[eligible])
        if label in ("split","both"):
            used = np.r_[a[take],b[take]]
            take |= split&~np.isin(a,used)
        yield label,np.flatnonzero(take)


def apply(groups,data,take):
    """A new track is named only by its context; arbitrary numbering carries no signal."""
    n = len(groups)
    chosen = data["context"][take]
    a,b = np.divmod(chosen,n)
    root = np.arange(n)
    if len(np.unique(np.r_[a,b[a!=b]]))!=len(a)+int((a!=b).sum()):
        raise ValueError("Conflicting exchanges")
    root[b]=a
    output=root[groups]
    for j,label in zip(take,a,strict=True):
        start,stop = data["offsets"][j:j+2]
        genes = data["first"][start:stop]
        if not len(genes) or not (output[genes]==label).all():
            raise ValueError("Missing or misplaced phase")
        output[genes]=n+label
    return np.unique(output,return_inverse=True)[1].reshape(-1)
