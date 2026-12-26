import numpy as np
import pytest

from giant_replay import schedule,verify


def test_all_pilot():
    ctx = dict(block=np.array([0,0,0,1,1,1,1,2]),size=np.array([3,4,1]),
               regime=np.array([1,1,0]),pilot=np.array([1,1,0],bool),weights=np.array([1,1,0]))
    entries = [dict(regime=1,block=0,genes=3),dict(regime=1,block=1,genes=4)]
    parts,mask = schedule(ctx,"full")
    assert parts==[("R557a","pilot")]
    assert list(mask)==[1]*7+[0]
    verify(entries,mask,ctx,mask,"full")
    with pytest.raises(ValueError):
        verify(entries[:1],mask,ctx,mask,"full")
    ctx["pilot"][1] = False
    assert len(schedule(ctx,"full")[0])==2
    single,subset = schedule(ctx,"pilot")
    assert list(subset)==[1]*3+[0]*5
    with pytest.raises(ValueError):
        verify(entries[:1],subset,ctx,subset,"pilot")
    ctx["weights"][0] = 2
    verify(entries[:1],subset,ctx,subset,"pilot")
    with pytest.raises(ValueError):
        schedule(ctx,"invalid")
