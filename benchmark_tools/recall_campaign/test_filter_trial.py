from types import SimpleNamespace

import numpy as np
import pytest

import filter_trial as probe


def arrays(x,y):
    return np.array(x,np.int32),np.array(y,np.int64)


@pytest.mark.parametrize("all_,expected",[
    (False,([3,2,1,0,3],[0,3,4,5])),
    (True,([3,2,1,0,0,1,2,3,3,0,1,2],[0,4,8,12]))
])
def test_prefix(all_,expected):
    a = arrays([3,2,3],[0,2,2,3])
    b = arrays([1,2,0],[0,2,3,3])
    z = probe.extend(a,b,4,3,all_)
    assert tuple(v.tolist() for v in z)==expected
    assert z[0].dtype==np.int32
    assert z[1].dtype==np.int64


@pytest.mark.parametrize("x,y",[
    ([2,2],[0,2]),([3],[0,1]),([-1],[0,1]),([2],[0,0])
])
def test_bad_candidate(x,y):
    with pytest.raises(ValueError):
        probe.extend(arrays(x,y),arrays([],[0,0]),3,1,True)


def test_bracket_relaxation(monkeypatch):
    monkeypatch.setattr(probe,"ORIGINAL",lambda *a,**kw:arrays(
        [2 if kw["min_total_hits"]==4 else 0],[0,1]))
    q = SimpleNamespace(species_file="q",num_sequences=1)
    t = SimpleNamespace(species_file="t",num_sequences=4)
    options = dict(k=4,min_total_hits=4,max_candidates_per_query=100)
    for policy,ids in zip(("base","one","all"),([2],[2,0],[2,0,1,3])):
        assert probe.nominate(policy,q,t,**options)[0].tolist()==ids
    with pytest.raises(ValueError):
        probe.nominate("other",q,t,**options)


def test_trial_argument_is_not_passed_to_cli(monkeypatch):
    monkeypatch.setattr(probe.sys,"argv",["script","all","input","--family_recovery"])
    argv = []
    monkeypatch.setattr(probe.orthohmm,"main",lambda args:argv.extend((args,probe.sys.argv[1:])))
    probe.main()
    assert argv==[["input","--family_recovery"]]*2
