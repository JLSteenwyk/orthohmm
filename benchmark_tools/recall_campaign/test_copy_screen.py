import numpy as np
from copy_screen import rules,supported


def test_copy_screen_evidence_is_shared_and_vetoed_over_entire_class():
    z = dict(block=np.array([2,2,3,4,4]),size=np.array([2,2,1,2,2]),
             direct=np.array([True,False,True,True,True]),margin=np.full((5,2),.10),
             witness=np.array([1,1,0,2,2]),reciprocal=np.array([.4,.4,.8,.2,.2]),
             tracks=np.zeros((5,2,3),int))
    z["tracks"][[0,2,3],0,0] = 1
    z["tracks"][4,0,1] = 2
    assert supported(z).tolist()==[True,True,True,False,False]
    variants = dict(rules(z))
    assert len(variants)==96
    assert variants["balanced_0.05_1_direct_both"].tolist()==[True,False,True,False,False]
    assert variants["max_0.05_2_expand_pre"].tolist()==[False,False,True,False,False]
    assert not variants["max_0.15_1_expand_none"].any()
