import numpy as np
import pytest

from founder_review import contrast,evaluate


def test_competing_losses_and_family_errors():
    labels = ["single","single","burst","burst","ancient","ancient","ancient"]
    truth = {(0,1),(2,3),(4,5)}
    new = {(0,1),(4,5),(4,6),(1,3)}
    records = {r["block"]:r for r in contrast(truth,new,truth,labels)}
    assert records["all"]["lost_tp"]==1 and records["all"]["added_fp"]==2
    assert records["between"]["added_fp"]==1
    assert records["burst"]["d_recall"]==-1 and records["ancient"]["d_precision"]==-.5


def test_founder_pairing_cannot_be_assumed():
    with pytest.raises(ValueError):
        evaluate(24,[],[],np.random.default_rng(61))
