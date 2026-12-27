import pytest
from group_outputs import counts


def test_not_transitive_calls():
    ref = {(1,2):True,(2,3):True,(3,4):True,(1,3):False,(1,4):True,(2,4):False}
    sp = {1:"a",2:"b",3:"c",4:"b"}
    def case(a,b):
        return b-a==1
    r = counts(ref,sp,case)
    assert (r["tp"],r["fp"],r["fn"])==(3,0,1)
    assert r["forced_fp"]==1 and r["omitted_positive"]==r["omitted_negative"]==1
    r = counts(ref,sp,lambda x,y:sp[x]!=sp[y])
    assert r["forced_fp"]==r["already_called_fp"]==1
    assert r["omitted_negative"]==r["omitted_positive"]==0
    with pytest.raises(ValueError):
        counts(ref,sp,lambda x,y:True)


def test_matching_count_not_matching_edge():
    ref = {(1,2):True,(2,3):True,(1,3):False,(1,4):False}
    r = counts(ref,dict(enumerate("0abcd")),lambda x,y:(x,y)!=(1,3))
    assert r["forced_fp"]==r["omitted_negative"]==r["fp"]==1
