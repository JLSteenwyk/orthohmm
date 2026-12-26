import pytest
import numpy as np
import dendropy
import tree_cross as c


def test_external_tokens_and_fixed_partition():
    tree=dendropy.Tree.get(data="((A,B),C);",schema="newick",rooting="force-rooted")
    ids={g:i for i,g in enumerate("abcdef")}
    labels={g:l for g,l in zip(ids,"ABCABC")}
    raw="((0_1:1,1_1:1):1,2_1:1,((0_2:1,1_2:1):1,2_2:1):2);"
    token={k:g for k,g in zip(["0_1","1_1","2_1","0_2","1_2","2_2"],ids)}
    a,x,y,choice=c.family(raw,token,labels,tree,ids,6)
    assert list(a[i] for i in range(6))==[0,0,0,3,3,3]
    assert np.array_equal(x,y)
    assert list(x)==[1,2,8,22,23,29]
    assert choice in ("reference","midpoint")
    with pytest.raises(ValueError):
        c.family(None,token,labels,tree,ids,6)
    with pytest.raises(ValueError):
        c.family(raw,{},labels,tree,ids,6)


def test_no_reconciliation():
    ids=dict(a=0,b=1,c=2)
    for groups,size in ((dict(a="A",b="B",c="C"),3),(dict(a="A",b="A",c="A"),0)):
        a,x,y,h=c.family(None,None,groups,None,ids,3)
        assert len(x)==len(y)==size and set(a.values())=={0}
