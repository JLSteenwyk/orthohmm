import pytest
from marker_panel import design,parameters,lock


def test_distinct_predeclared_challenges():
    assert "partial_markers.py" in lock()
    root,first = design(32)
    second,other = design(64)
    assert first[0]==73262301 and other[0]==73262401
    assert root!=second and len(set(first+other))==20
    assert parameters(dict(T={},G={}),32)==dict(T=dict(TOTAL_LINEAGES="32"),
                                                 G=dict(DUPLICATION="f:20",LOSS="f:16"))
    with pytest.raises(ValueError):
        parameters(dict(T={},G={}),52)
