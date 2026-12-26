import numpy as np
import pytest

from fragment_space import evidence,segments,trial,source


def test_crossing_calls():
    g = np.array([0,1,1])
    calls = np.array([1,5])
    assert source.crossing("phy",g,calls)==1
    assert calls.tolist()==[1,5]
    with pytest.raises(ValueError):
        source.crossing("seq",g,calls)


def test_coverage():
    names = list("abcde")
    mask = {"a":"left","b":"left","c":"right"}
    assert segments(names,mask,np.array([1,2,4,19])).tolist()==["same","opposite","one","neither"]
    sp = np.array([0,1,2,1,2],np.int32)
    length = np.array([70,120,120,70,130])
    g = np.array([0,1,1,2,2],np.int32)
    x = np.array([0,1,2],np.int32)
    y = np.array([1,0,4],np.int32)
    h = trial.rec.evidence.leaders(sp,(x,y,np.array([10.,10.,20.])))
    blank = np.empty(0,np.int32)
    info = (g,sp,length,h,((x,y),(blank,blank)),np.array([1,2,9]))
    result = evidence(*info,"phy")
    assert result["direct"].tolist()==[True,False,False]
    assert result["family_hit"].tolist()==result["length_only"].tolist()==[True,True,False]
    assert result["overlap"].tolist()==[False,False,True]
    assert not evidence(*info,"seq")["length_only"].any()
