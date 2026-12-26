import numpy as np
from rate_screen import variants,components,COUNT,BASES


def test_original_rates_threshold_and_abstention():
    x=np.array([1.,np.nan,1.5,1.6])
    d={name:dict(a=np.arange(4),excess_fast=x,excess_shrink=x,parent=np.arange(4))
        for name in ("retained",*BASES)}
    rows={k:(take,revert) for k,_,take,revert in variants(d)}
    assert len(rows)==COUNT==64
    name=next(iter(BASES))
    assert list(rows[name+":new_fast_1.5"][0])==[True,True,True,False]
    assert list(rows[name+":affirm_fast_1.5"][0])==[True,False,True,False]
    assert list(rows[name+":both_fast_1.5"][1])==[3]
    assert components(name+":both_fast_1.5")==["retained:fast_1.5",name+":new_fast_1.5"]
