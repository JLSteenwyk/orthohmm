from itertools import combinations, product

import numpy as np
import pytest

from common import HERE,digest
import path_quartets as q


def test_locked():
    assert digest(HERE/"PATH_QUARTETS.md")==q.LOCK


def tree(text,n=5):
    return q.distances(text,list("ABCDEF"[:n]))


def separated(dist,x,y,u,v):
    # Four-point condition independent of location calculation and rooting.
    return dist[x,y]+dist[u,v] > min(dist[x,u]+dist[y,v],dist[x,v]+dist[y,u])


def simple(x,y,sp,top,dist):
    sharing,conflicts = [],0
    for s,(u,v) in enumerate(zip(top[x],top[y])):
        if min(u,v)<0:
            continue
        if u==v:
            sharing.append(s)
        else:
            conflicts+=1
    locations = []
    for w in sharing:
        if all(separated(dist,sp[x],sp[y],w,z) for z in locations):
            locations.append(w)
    level = max([0]+[1+int(separated(dist,sp[x],sp[y],a,b)) for a,b in combinations(sharing,2)
                     if top[top[x,a],b]==top[x,b]])
    return len(sharing),conflicts,len(locations),level


def dense(edges,n):
    top = np.full((n,n),-1,np.int32)
    for x,y in edges:
        top[x,y],top[y,x] = y,x
    return top


def test_all_five_leaf_graphs():
    n=5
    sp = np.arange(n)
    trees = [tree(s) for s in ("((A,B),(C,(D,E)));","(D,(E,(C,(B,A))));","(A,B,C,D,E);")]
    edges = list(combinations(range(n),2))
    for include in product((False,True),repeat=len(edges)):
        top = dense([e for e,b in zip(edges,include) if b],n)
        for x,y in edges:
            if top[x,y]<0:
                continue
            observed = [q._witnesses(x,y,sp,top,d) for d in trees]
            assert observed==[simple(x,y,sp,top,d) for d in trees]
            assert observed[0]==observed[1]
            assert observed[-1][-1]<2


def test_distances_and_invalid_names():
    assert np.array_equal(tree("((A:3,B:12),(C,(D,E)));"),tree("((A,B),(C,(D,E)));"))
    for text in ("((A,A),(C,(D,E)));","((A,B),C);","((A,B),(C,D,F));"):
        with pytest.raises(ValueError,match="taxa"):
            tree(text)


def test_ties_across_batches():
    sp = np.array([0,1,1,2,2])
    x = np.array([0,0,1,2,0,3,4,1,4,0,0],np.int32)
    y = np.array([1,2,0,0,3,0,0,4,1,4,0],np.int32)
    score = np.array([4,4,4,4,3,6,5,1,4,4,10.])
    for direction in (1,-1):
        for j in range(len(x)+1):
            batches = [tuple(arr[::direction][sl] for arr in (x,y,score))
                       for sl in (slice(j),slice(j,None))]
            top,summary = q.neighbors(sp,batches)
            assert top[0].tolist()==[-1,-1,4]
            assert top[4].tolist()==[0,1,-1]
            assert summary["reciprocal"]==2 and summary["tied"]==1
    for bad in (np.zeros_like(score), np.full_like(score,np.nan), score[1:]):
        with pytest.raises(ValueError,match="directed"):
            q.neighbors(sp,[(x,y,bad)])


@pytest.mark.parametrize("seed",range(20))
def test_competing_copies(seed):
    rng = np.random.default_rng(seed)
    n = 30
    sp = np.r_[np.arange(5),rng.integers(5,size=n-5)]
    g = rng.integers(20,size=n)
    d = tree("((A,B),(C,(D,E)));")
    x,y = (v.reshape(-1) for v in np.indices((n,n)))
    score = rng.integers(1,12,size=n*n)
    top,details = q.neighbors(sp,[(x,y,score)])
    (pairs,links,info),meta = q.observations(g,sp,top,d,details["reciprocal"])
    z = {v:set(sp[g==v]) for v in np.unique(g)}
    ok = {(i,j) for i,j in combinations(range(n),2) if top[i,sp[j]]==j and not z[g[i]]&z[g[j]]}
    assert set(zip(*np.divmod(pairs,n)))==ok
    for index,(a,b) in enumerate(zip(*np.divmod(pairs,n))):
        assert tuple(info[index])==simple(a,b,sp,top,d)
        assert tuple(np.divmod(links[index],n))==tuple(sorted([g[a],g[b]]))
    for label,choice,direct,r in q.matches(n,pairs,links,info):
        assert len(choice)==r["matches"]
        assert len(direct)==r["direct"]
        new,keys,extra = q.combine(g,np.empty(0,np.int64),sp,choice,direct)
        assert np.array_equal(keys,extra)
        assert np.unique(g).size-np.unique(new).size==len(choice)
        assert set(extra)=={i*n+j for i,j in combinations(range(n),2) if new[i]==new[j] and g[i]!=g[j]}


def test_ties_and_conflicts_invalidate_whole_link():
    links = np.array([1,2,13])
    assert q.strongest(10,links,np.array([7,7,1])).tolist()==[False]*3
    assert q.strongest(10,links,np.array([0,1,1])).tolist()==[False,True,True]
    # Both pairs support a path quartet. One has a competing copy elsewhere.
    out = {k:len(x) for k,x,_,_ in q.matches(10,np.array([2,13]),np.array([1,1]),
                                             np.array([[2,0,2,2],[3,1,2,2]]))}
    assert out=={k:int(k in ("plain","unvetoed")) for k in q.RULES}
    with pytest.raises(ValueError,match="Invalid witness"):
        list(q.matches(5,np.array([2]),np.array([1]),np.array([[2,0,1,2]])))
    with pytest.raises(ValueError,match="Competing"):
        q.cross(np.arange(3),np.array([1,2]))


def test_empty_and_maximum():
    for n in (1,3,199,200,201):
        groups=np.zeros(n,dtype=int)
        groups[-1] = int(n>1)
        sp=groups.copy()
        top=np.full((n,int(sp.max())+1),-1,np.int32)
        if n>1:
            top[0,1],top[-1,0]=n-1,0
        data,record=q.observations(groups,sp,top,np.zeros((top.shape[1],)*2,np.int32),int(n>1))
        assert record["large"]==int(n>200)
        assert record["considered"]==int(1<n<=200)
        assert len(list(q.matches(n,*data)))==6
