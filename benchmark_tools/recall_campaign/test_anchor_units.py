import pytest

import anchor_units as a
from journal_groups import intersections


REFS = [({"a","b","c"},{"u"}),({"d","e"},set())]
ORIGINAL = [{"a","b","x"},{"c"},{"u","d","e"}]
NEW = [{"c","b","a","u"},{"x"},{"d","e"}]


def test_original_pairing_and_anonymity():
    _,old = intersections(REFS,ORIGINAL,set())
    _,new = intersections(REFS,NEW,set())
    x,y = a.anchors(ORIGINAL,REFS,old),a.anchors(NEW,REFS,new)
    assert x=={"a":(2,1,3),"b":(2,1,3),"c":(1,0,1),"d":(2,1,3),"e":(2,1,3)}
    assert y["a"]==(3,0,4) and y["d"]==(2,0,2)
    data = a.joint("model",REFS,x,y)
    assert len(data)==3
    assert [(r["count"],r["unit"],r["old_hit"],r["old_out"],r["new_hit"],r["new_out"])
            for r in data]==[(1,1,1,0,3,0),(2,1,2,1,3,0),(2,2,2,1,2,0)]
    with pytest.raises(ValueError,match="Unpaired"):
        a.joint("model",REFS,x,dict(y,extra=(1,1,1)))
    with pytest.raises(ValueError,match="Not a reference partition"):
        a.joint("model",REFS[:1],x,y)


@pytest.mark.parametrize("groups,refs,reason",[
    (ORIGINAL[:-1],REFS,"Missing"),(ORIGINAL+[{"b"}],REFS,"Duplicate"),
    (ORIGINAL,REFS+REFS,"Conflicting references"),
    (ORIGINAL,[({"a"},{"a"})],"Conflicting mask"),
    (NEW,REFS,"Different R1033"),
])
def test_reject_incomplete(groups,refs,reason):
    with pytest.raises(ValueError,match=reason):
        a.anchors(groups,refs,intersections(REFS,ORIGINAL,set())[1])
