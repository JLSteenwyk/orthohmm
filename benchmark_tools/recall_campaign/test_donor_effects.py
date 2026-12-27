import pytest

import donor_effects as p
import donor_pruning as q


def test_control_and_step_balance():
    assert p.ORDER==q.RULES
    r = dict(proposals="92",occupied="33",multi="4",within="7",between="48",
             added="55",old_calls="200",calls="255")
    def row(step,n,lost,**kw):
        return dict(rule="vacant",step=step,remaining=n,path=lost,triple=0,both=0)|kw
    history = [row(1,56,1,triple=1,both=1),row(2,55,1),row(3,55,0)]
    assert p.trace("vacant",r,history[::-1])==3
    for bad in ([],history[:-1],history+[row(4,55,0)],[row(1,55,0),row(2,55,0)]):
        with pytest.raises(ValueError):
            p.trace("vacant",r,bad)
    assert p.trace("unique",r,[dict(row(1,55,0),rule="unique")])==1


def test_graph_conditions_cannot_disappear_at_collection():
    r = dict(proposals=100,occupied=30,multi=20,added="12",additions="x",membership="y",pair_hash="z")
    check = dict(r,checked="12",incidences=5,incompatible=1)
    p.validate("path_only",r,check,1)
    with pytest.raises(ValueError):
        p.validate("vacant",r,check,1)
    with pytest.raises(ValueError):
        p.validate("slots",r,check,0)
    with pytest.raises(ValueError):
        p.validate("open",r,dict(check,checked="11",incompatible=0),1)
