import pytest

from tie_effects import distance


def test_opposite_sham_and_moved_calls():
    a = dict(calls="a",tp=1,fp=1,predicted_pairs=2,precision=.5,recall=1,f1=2/3)
    b,c = dict(a,calls="b"),dict(a,calls="c")
    item = dict(original=2,switched=2,resolved=1,induced=1,remaining=2)
    change = distance(item,a,b,c)
    assert change["dF"]==0 and change["cell_changed"] and not change["resolved_all"]
    assert distance(dict(item,resolved=2,induced=0,remaining=0),a,b,b)["resolved_all"]
    for k in item:
        with pytest.raises(ValueError):
            distance(dict(item,**{k:item[k]+1}),a,b,c)
    with pytest.raises(ValueError):
        distance(item,a,b,b)
