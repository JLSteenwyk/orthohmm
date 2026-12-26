import numpy as np
from contrast_score import masks,external_rules,internal_rules


def test_controls_and_site_gates_are_nested():
    arr = np.array([[0,0,0,48,0,0],[0,0,0,47,0,0],[1,1,55,55,-3,2],
                    [2,2,62,62,1,2],[3,1,12,62,-2,0]])
    cases = dict(masks(arr))
    assert cases["direct.0.all"].tolist()==[1,0,0,1,0]
    assert cases["direct.1.test"].tolist()==[0,0,0,0,0]
    assert cases["young.1.test"].tolist()==[0,0,1,1,0]
    assert cases["direct.1.veto"].tolist()==[1,1,0,1,0]
    assert len(cases)==25
    truth = np.ones(5,bool)
    z = dict(valid=truth,strict=truth,votes=np.full(5,3,int),rbh=truth,direct=truth,local=np.ones(5),
             align=np.tile([1.,.5,0.,0.],(5,1)),contradicted=~truth,weak70=np.full(5,7),
             weak90=np.full(5,7),site=arr)
    ext,local = dict(external_rules(z)),dict(internal_rules(z))
    assert len(ext)==225 and len(local)==200
    for base,screen in (("narrow_both",ext),("weak70_strict_leader",local)):
        assert screen[base+":none"].all()
        assert screen[base+":young.1.test"].tolist()==[0,0,1,1,0]
