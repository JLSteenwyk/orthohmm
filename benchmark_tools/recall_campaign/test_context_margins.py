from types import SimpleNamespace
import dendropy
import numpy as np
import pytest

import context_margins as m


def species_tree(s):
    return dendropy.Tree.get(data=s,schema="newick",rooting="force-rooted")


def test_relabel():
    guide,lookup = m.guide_indices(species_tree("((A,B),(C,D));"))
    d = SimpleNamespace(sp=np.array([3,2,1,0]), ids=dict(zip("abcd",range(4))))
    sp = m.assignment(d,lookup,dict(zip("abcd","ABCD")))
    ids = np.array([10,7,3,9],np.int64)
    supplied = np.full(11,-1)
    supplied[ids] = sp
    x = m.evaluate(guide,supplied,ids,11,
            "(g00000000:1,g00000001:1,(g00000002:1,g00000003:1):1);")
    y = m.evaluate(guide,supplied,ids,11,
            "((g00000001,g00000000),(g00000003,g00000002));")
    assert set(x[0]) == set(y[0]) and len(x[0]) == 6
    np.testing.assert_allclose(x[1],y[1],atol=1e-12)
    assert m.evaluate(guide,supplied,ids,11,"(g00000000,g00000001,g00000002,g00000003);") is None


def test_invalid_inputs():
    with pytest.raises(ValueError,match="Nonbinary"):
        m.guide_indices(species_tree("(A,B,C);"))
    with pytest.raises(ValueError,match="Mismatched"):
        m.topology("(x,y,z);",3)
    with pytest.raises(ValueError,match="Species mismatch"):
        m.assignment(SimpleNamespace(sp=np.array([0,0]),ids=dict(a=0,b=1)),
                     dict(A=1,B=2),dict(a="A",b="B"))
