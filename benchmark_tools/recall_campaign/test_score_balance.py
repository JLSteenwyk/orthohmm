from itertools import product

import pytest

import score_balance as s


def test_interaction():
    x = {(a,b): 2+3*a-4*b+a*b for a,b in product(s.POINTS, repeat=2)}
    for a,b in x:
        joint, gate, shift, both = s.effect(x,a,b)
        assert (joint, gate, shift, both) == (x[a,b]-2,3*a,-4*b,a*b)


def test_gate_populations():
    control = dict(hits="7", tested="17")
    blocks = [dict(block="0", tested="17", passed="7", pass_by_one="3", miss_by_one="1")]
    assert s.population("ob",control,blocks) == {-1:4,0:7,1:8}
    with pytest.raises(ValueError, match="Incomplete"):
        s.population("ob",control,blocks*2)
    with pytest.raises(ValueError, match="Different"):
        s.population("ob",dict(control,hits="6"),blocks)


def test_unchanged_rate_is_not_sufficient():
    anchor = dict(tp="1",fp="1",fn="1",precision=".5",recall=".5",f1=".5",
                  native="70",groups_hash="group0",pair_hash="P")
    row = dict(anchor,gate="0",shift="0",passed="2",common="1",novel="1",native="P",
               retained_tp="1",retained_fp="1",cross="70",partition="group0",
               **{k:"0" for k in s.CHANGES}, **{"delta_"+m:"0" for m in s.METRICS})
    args = anchor,{0:2},{"novel":"1"}
    s.checks(row,*args)
    for k in ("native","partition","retained_tp","cross","added_fp","common","novel","delta_f1"):
        with pytest.raises(ValueError):
            s.checks(dict(row, **{k:"5"}),*args)
