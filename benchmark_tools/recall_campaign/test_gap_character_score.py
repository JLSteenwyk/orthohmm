import numpy as np
import gap_character_score as score


def test_gap_controls_use_only_hmm_supported_arms():
    b=np.ones(4,bool)
    z=dict(local=b.astype(float),valid=b,votes=3*b,strict=b,rbh=b,direct=b,site=np.zeros((4,6)),
           gap=np.array([[0,0,0,0,0,0],[1,0,0,0,0,1],[1,1,0,1,1,2],[3,3,2,0,0,4]]),
           weak70=b*7,weak90=b*7,align=np.array([[1,1,1,0]]*4),contradicted=~b)
    for inside,n in [(False,6),(True,8)]:
        observed=dict(score.rules(z,inside))
        assert len(observed)==10*n
        for name,take in observed.items():
            assert "_tree:" not in name
            if name.endswith(":none"):
                assert take.all()
            elif name.endswith(":exclusive"):
                assert take.tolist()==[False,False,False,True]
            elif name.endswith(":veto"):
                assert take.tolist()==[True,True,False,True]
            elif name.endswith(":distinguishes"):
                assert take.tolist()==[False,False,True,True]
