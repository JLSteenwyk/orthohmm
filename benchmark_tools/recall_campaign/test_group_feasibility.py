from collections import Counter
from types import SimpleNamespace
import pytest

import group_feasibility as g


def test_joint_partial_and_protected():
    yes = Counter({(1,2):2,(2,3):2,(4,5):1,(5,6):1,(7,8):1})
    no = Counter({(1,3):1,(4,6):1})
    whole = g.connected(yes)
    for name,n in (("all",3),("clean",1),("four",2)):
        out,t = g.assignment(name,whole,yes,no,set())
        assert t==n and g.joined(out,7,8)
        assert g.joined(out,1,3)==(name!="clean")
        assert g.joined(out,4,6)==(name=="all")
        other,_ = g.assignment(name,whole,yes,no,{(4,5)})
        assert g.joined(other,4,5)
        assert g.joined(other,4,6)==(name=="all")
    with pytest.raises(ValueError):
        g.assignment("clean",whole,yes,no,{(4,6)})


def test_joint_score_uses_cross_eligibility():
    panel = SimpleNamespace(sp={1:"a",2:"b",3:"b",4:"a"},
        vg={(1,2):"A",(3,4):"B"},labels={1:"A",2:"A",3:"B",4:"B"},
        sets={"T":{"F":{(1,2):True,(1,3):False,(1,4):True,(2,3):False}}})
    counts = g.score(panel,{1:1,2:1,3:1,4:1})
    assert counts=={"VGNC":[(2,2,0,1.)],"T":[(1,1,1,1.)]}
    assert g.score(panel,{})["T"]==[(0,0,2,1.)]
