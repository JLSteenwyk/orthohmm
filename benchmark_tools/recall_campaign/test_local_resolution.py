import itertools

import dendropy
import numpy as np
import pytest
from local_resolution import State,code,blocks,fixed,optimum,reconcile

# ((0,1)3,2)4
LCA = np.array([[0,3,4,3,4],[3,1,4,3,4],[4,4,2,4,4],[3,3,4,3,4],[4,4,4,4,4]])
DEPTH = [2,2,1,1,0]


def brute(indices,taxa,penalty):
    # Enumerate binary refinements, derive loss counts on each branch.
    if len(indices)==1:
        yield taxa[indices[0]],{taxa[indices[0]]},0,set(),set(),False
        return
    for n in range(1,len(indices)):
        for l in itertools.combinations(indices,n):
            if indices[0] not in l:
                continue
            r = [i for i in indices if i not in l]
            for a,s,x,h,j,u in brute(l,taxa,penalty):
                for b,t,y,g,k,v in brute(r,taxa,penalty):
                    m = LCA[a,b]
                    dup = a==m or b==m
                    count = x+y+penalty*dup+sum(DEPTH[i]-DEPTH[m]-int(not dup) for i in (a,b))
                    block = bool(u or v or (m==4 and s&t))
                    cross = set() if s&t or block else {code(i,j) for i in l for j in r}
                    yield m,s|t,count,h|g|cross,j|k|(set() if dup else cross),block


@pytest.mark.parametrize("penalty",[1,2])
def test_exhaustive_optima(penalty):
    ambiguous = 0
    for taxa in itertools.product(range(3),repeat=4):
        result = optimum([State(1<<i,i) for i in taxa],LCA,DEPTH,penalty)
        choices = list(brute(list(range(len(taxa))),taxa,penalty))
        assert len(choices)==15
        good = [x for x in choices if x[2]==min(q[2] for q in choices)]
        assert result.cost==good[0][2] and result.ways==len(good)
        assert result.ever==any(r[-1] for r in good)
        assert result.always==all(r[-1] for r in good)
        assert result.allowed==sum(set.union(*(q[3] for q in good)))
        assert result.certain==sum(set.intersection(*(q[3] for q in good)))
        assert result.strict==sum(set.intersection(*(q[4] for q in good)))
        ambiguous += int(result.allowed!=result.certain)
    assert ambiguous>0


def test_inherited_root_duplication_and_tied_child_no_closure():
    control = fixed([State(1,0),State(4,2)],LCA)
    assert control.strict==1
    ambiguous = fixed([State(1,0,True,False),State(4,2)],LCA)
    assert ambiguous.allowed==1 and ambiguous.certain==0
    blocked = fixed([State(1,0,True,True),State(4,2)],LCA)
    assert blocked.allowed==0


def test_only_weak_measured_interior_edges_are_collapsed():
    tree = dendropy.Tree.get(data="[&R] (((a,b)0.1,(c,d)0.9)0.1,e);",schema="newick")
    assert blocks(tree,.7)[1:]==(1,0)
    assert blocks(tree,.7,limit=2)[1:]==(1,1)
    ids = {s:i for i,s in enumerate("abcde")}
    sp = [0,1,0,1,2]
    old,stats = reconcile(tree,ids,sp,LCA,DEPTH,0,1)
    assert stats["solved"]==0
    assert {(i,j) for a,b,_ in old for i in a for j in b}=={(0,1),(2,3),(0,4),(1,4),(2,4),(3,4)}
    new,other = reconcile(tree,ids,sp,LCA,DEPTH,.9,1)
    assert other["solved"]==1 and new
    with pytest.raises(ValueError):
        optimum([State(1,0)]*8,LCA,DEPTH,1)
