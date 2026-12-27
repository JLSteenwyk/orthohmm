from fractions import Fraction
from itertools import product

import pytest

import path_balance as b


def row(t,f):
    return dict(tp=t,fp=f,fn=11-t,common_tp=1,common_fp=2,
                shared_sha="fixed",truth_sha="labels",genes=10,positives=11)


def test_identity_for_all_small_discordances():
    for x,y,u,v in product(range(5),repeat=4):
        a,c=row(1+x,2+y),row(1+u,2+v)
        high=b.decomposition(a,c,x,y)
        low=b.decomposition(a,c,-u,-v)
        for k in b.METRICS:
            assert type(high[k]) is Fraction
            assert high[k]+low[k]==b.rates(a)[k]-b.rates(c)[k]


def test_missing_zero_cells_and_spurious_conservation():
    ab = [row(2,4),row(1,3)]
    records=[dict(arm="hmm",path="arm_hits",direct="neither",other_path="1",tp=1,fp=2),
             dict(arm="diamond",path="same_edges",direct="both",other_path="1",tp=0,fp=1)]
    profile={(a,s):v for a,s,v in b.binned(ab,records)}
    assert len(profile)==11
    assert profile["direct","own_only"]["f1"]==0
    assert profile["path","same_edges"]["f1"]>0
    for incomplete in (records[:1], records+records, [records[0],dict(records[1],other_path="0")]):
        with pytest.raises(ValueError):
            list(b.binned(ab,incomplete))


def test_identical_partitions_include_discordance_zeros():
    parts=list(b.binned((row(1,2),row(1,2)),[]))
    assert len(parts)==11
    assert all(not any(v.values()) for a,s,v in parts)


def test_different_truth_rejected():
    with pytest.raises(ValueError):
        b.decomposition(row(4,2),dict(row(2,2),fn=1),2,0)
    with pytest.raises(ValueError):
        list(b.binned((dict(row(1,2),truth_sha="other"),row(1,2)),[]))
    with pytest.raises(ValueError):
        b.rates(row(0,0))
