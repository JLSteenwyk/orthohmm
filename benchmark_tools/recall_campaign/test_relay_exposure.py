import numpy as np
import pytest
import relay_exposure as e
from panel import rows


def test_ablation_gate_in_both_modes():
    for tag,winner in [("R601",e.CODE),("R602",None)]:
        s = list(rows(e.HERE/(tag+"_screen.tsv")))
        m = list(rows(e.HERE/(tag+"_scores.tsv")))
        assert e.select(s,m)==winner
        assert e.select(s,[dict(r,vs_no_relay_f1=.0019) for r in m]) is None
        with pytest.raises(ValueError):
            e.select(s,m[1:])


def test_no_new_hit_keeps_all_original_calls():
    g = np.array([0,0,1,2])
    assert e.infer(g,None,None,None,None,([],[],[])) is g
