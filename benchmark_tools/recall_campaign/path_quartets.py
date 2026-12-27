"""R929. Complementary, one-pass joins with reciprocal quartets. No evaluation inputs."""
from io import StringIO

import numpy as np
from Bio import Phylo
from numba import njit

from reference import contains, packed


LOCK = "6c843cf13421acaae10ec06f0bbd969456781d9b26612e1d6af81e126e963f6c"
RULES = ("plain","clean","two","clique","path","unvetoed")
PRIMARY = "path"


def distances(text, names):
    """Unit edges only: two tips attach at the same point iff d(x,z)-d(y,z) agrees."""
    tree = Phylo.read(StringIO(text),"newick")
    leaves = tree.get_terminals()
    lookup = {v.name:v for v in leaves}
    if not names or set(lookup)!=set(names) or not len(leaves)==len(lookup)==len(names):
        raise ValueError("Guide taxa differ")
    for node in tree.find_clades():
        node.branch_length = 1
    return np.array([[tree.distance(lookup[a],lookup[b]) for b in names] for a in names],np.int32)


@njit
def _insert(species, best, top, x, y, score):
    for i in range(len(x)):
        a,b = x[i],y[i]
        t = species[b]
        if species[a]==t:
            continue
        if score[i]>best[a,t]:
            best[a,t] = score[i]
            top[a,t] = b
        elif score[i]==best[a,t] and top[a,t]!=b:
            top[a,t] = -2


@njit
def _reciprocate(sp, top):
    # Every mutual edge survives in both directions regardless of traversal.
    edges = 0
    for i in range(len(top)):
        for j in range(top.shape[1]):
            target = top[i,j]
            if target<0 or top[target,sp[i]]!=i:
                top[i,j] = -1
            elif i<target:
                edges += 1
    return edges


def neighbors(sp, batches):
    n = len(sp)
    if (sp.ndim!=1 or not n or n>np.iinfo(np.int32).max or sp.dtype.kind not in "iu"
            or int(sp.min())<0 or int(sp.max())>=n):
        raise ValueError("Invalid integer taxa")
    best = np.zeros((n,int(sp.max())+1),np.float64)
    top = np.full(best.shape,-1,np.int32)
    for q,t,score in batches:
        if (not q.shape==t.shape==score.shape or score.ndim!=1 or q.dtype.kind not in "iu"
                or t.dtype.kind not in "iu" or np.any(q<0) or np.any(q>=n)
                or np.any(t<0) or np.any(t>=n) or not np.all(np.isfinite(score)) or np.any(score<=0)):
            raise ValueError("Invalid directed scores")
        _insert(sp,best,top,q,t,score)
    tied = int((top==-2).sum())
    unique = int((top>=0).sum())
    k = _reciprocate(sp,top)
    return top,dict(reciprocal=k,tied=tied,unique=unique)


@njit
def _witnesses(x, y, species, top, dist):
    a,b = species[x],species[y]
    shared = np.empty(top.shape[1],np.int32)
    votes, conflicts, locations, level = 0,0,0,0
    for t in range(top.shape[1]):
        u,v = top[x,t],top[y,t]
        if u<0 or v<0:
            continue
        if u!=v:
            conflicts += 1
            continue
        new = True
        delta = dist[a,t]-dist[b,t]
        for p in range(votes):
            h = shared[p]
            different = dist[a,h]-dist[b,h]!=delta
            if not different:
                new = False
            if level<2 and top[u,h]==top[x,h]:
                level = 2 if different else 1
        locations += int(new)
        shared[votes] = t
        votes += 1
    return votes,conflicts,locations,level


@njit
def _observations(groups, sp, top, dist, size, cap):
    n,k = top.shape
    present = np.zeros((len(size),k),np.bool_)
    for x in range(n):
        present[groups[x],sp[x]]=True
    pairs = np.empty(cap,np.int64)
    link = np.empty(cap,np.int64)
    info = np.empty((cap,4),np.int32)
    same, large, overlap, found = 0,0,0,0
    for x in range(n):
        for t in range(k):
            y = top[x,t]
            if y<=x:
                continue
            a,b = groups[x],groups[y]
            if a==b:
                same+=1
                continue
            if size[a]+size[b]>200:
                large+=1
                continue
            for z in range(k):
                if present[a,z] and present[b,z]:
                    break
            else:
                if found>=cap:
                    raise ValueError("Reciprocal budget mismatch")
                pairs[found]=x*n+y
                link[found]=min(a,b)*n+max(a,b)
                info[found,:]=_witnesses(x,y,sp,top,dist)
                found+=1
                continue
            overlap+=1
    return pairs[:found].copy(),link[:found].copy(),info[:found].copy(),same,large,overlap


def observations(groups, species, top, dist, count):
    n,k = top.shape
    if (n!=len(species) or k!=int(species.max())+1 or groups.shape!=(n,) or dist.shape!=(k,k)
            or groups.dtype.kind not in "iu" or groups.min()<0 or groups.max()>=n
            or top.min() < -1 or top.max()>=n or count<0):
        raise ValueError("Invalid graph")
    pairs,link,info,same,large,overlap = _observations(groups,species,top,dist,np.bincount(groups),count)
    if len(pairs)+same+large+overlap!=count or len(np.unique(pairs))!=len(pairs):
        raise ValueError("Wrong number of reciprocal edges")
    return (pairs,link,info),dict(same=same,large=large,overlap=overlap,considered=len(pairs))


def strongest(n, groups, scores):
    """No selection by protein or group identifiers, even on exact score ties."""
    x,y = np.divmod(groups,n)
    top = np.zeros(n,np.int64)
    np.maximum.at(top,x,scores)
    np.maximum.at(top,y,scores)
    mx,my = top[x]==scores,top[y]==scores
    multiplicity = np.bincount(np.r_[x[mx],y[my]],minlength=n)
    return (scores>0)&mx&my&(multiplicity[x]==1)&(multiplicity[y]==1)


def matches(n, pairs, link, info):
    groups,idx = np.unique(link,return_inverse=True)
    idx = idx.reshape(-1)
    votes,conflicts,locations,level = info.T
    if (np.any(locations>votes) or np.any((level>0)&(votes<2)) or np.any((level==2)&(locations<2))
            or np.any(info<0) or np.any(level>2)):
        raise ValueError("Invalid witness accounting")
    clean = np.bincount(idx[conflicts>0],minlength=len(groups))==0
    for name,rule in zip(RULES,(votes>=0,clean[idx],clean[idx]&(votes>=2),clean[idx]&(level>=1),
                                clean[idx]&(level==2),level==2),strict=True):
        counts = np.bincount(idx[rule],minlength=len(groups))
        use = strongest(n,groups,counts)
        chosen = groups[use]
        direct = np.sort(pairs[rule & use[idx]])
        yield name,chosen,direct,dict(proposals=int((counts>0).sum()),eligible=int(rule.sum()),
                                        matches=len(chosen),direct=len(direct))


def cross(groups, keys):
    n = len(groups)
    x,y = np.divmod(keys,n)
    if np.any(x>=y) or np.any(x<0) or np.any(y<0) or len(np.unique(np.r_[x,y]))!=2*len(keys):
        raise ValueError("Competing or invalid joins")
    target = np.arange(n)
    target[y]=x
    _,merged = np.unique(target[groups],return_inverse=True)
    size = np.bincount(groups,minlength=n)
    offsets = np.r_[0,size.cumsum()]
    members = np.argsort(groups,kind="stable")
    added = np.empty(int((size[x]*size[y]).sum()),np.int64)
    if np.any(size[x]+size[y]>200) or np.any(size[x]*size[y]==0):
        raise ValueError("Invalid family size")
    j = 0
    for i,k in zip(x,y,strict=True):
        a = members[offsets[i]:offsets[i+1]]
        b = members[offsets[k]:offsets[k+1]]
        z = len(a)*len(b)
        added[j:j+z] = packed(np.repeat(a,len(b)),np.tile(b,len(a)),n)
        j+=z
    return merged.reshape(-1),np.sort(added)


def combine(groups, prior, sp, links, direct):
    n = len(sp)
    merged,added = cross(groups,links)
    a,b = np.divmod(added,n)
    if (np.any(sp[a]==sp[b]) or not contains(added,direct).all() or contains(prior,added).any()
            or np.any(added[1:]<=added[:-1]) or not np.all(merged[a]==merged[b])):
        raise ValueError("Invalid induced calls")
    return merged,np.sort(np.r_[prior,added]),added
