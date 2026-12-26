import numpy as np
import pytest
from calibration_score import evidence,variants,PRIMARY


def test_mutual_accounts_for_ties_and_occupied_partners():
    g,sp = np.arange(5),np.array([0,1,1,2,0])
    # 0-1 and 0-2 tied, while 1-3 is blocked by 2-3; 3-4 is novel.
    keys = np.array([1,2,8,19])
    z = evidence(keys,g,sp,np.array([13]),np.array([.98,.98,.995,.98]),.97)
    assert z["mutual"].tolist()==[False,False,False,True]
    r, = (v for v in variants(g,sp,z) if v[0]==PRIMARY)
    assert r[2].tolist()==[19] and r[3]==1
    with pytest.raises(ValueError):
        evidence(keys,g,sp,np.array([13]),np.array([.98,.98,np.nan,.98]),.97)
