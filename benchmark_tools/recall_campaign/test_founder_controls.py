import pytest
from founder_controls import validate_pair


def test_matched_search_and_failures():
    x = dict(hits={"names":"x","scores":"y"},status="no_connected_markers")
    validate_pair(x,x.copy())
    for y in (dict(x,hits={"scores":"y"}),dict(x,status="complete")):
        with pytest.raises(ValueError):
            validate_pair(x,y)
