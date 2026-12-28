"""Worked examples and boundary checks for the supplementary methods."""
import pytest

import recovery_examples as x


def test_reduced_words():
    control = x.representatives()
    assert control["illustration_score"] == 36/47
    assert control["representatives"] == "2,1,0"
    assert control["classes"] == "AG C DENQ FWY H ILMV KR P ST"


@pytest.mark.parametrize("phy,cutoff",[(True,75),(False,50)])
def test_shorter_length(phy,cutoff):
    assert x.intact(phy,shorter=cutoff-1)["join"]==0
    assert x.intact(phy,shorter=cutoff)["join"]==1
    assert x.intact(phy,shorter=cutoff+1)["join"]==1


def test_one_link_does_not_force_a_join():
    assert x.intact(True)["medium"]==4
    assert x.intact(True,split=True)["medium"]==0
    assert x.intact(False,rival=True)["join"]==0
    assert x.intact(True,rival=True)["join"]==1


def test_two_distinct_singleton_policies():
    assert x.isolated(False)==4
    assert x.isolated(True)==3
