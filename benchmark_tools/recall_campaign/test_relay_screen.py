import numpy as np
import pytest

from relay_screen import require_new,contrast


def test_require_internal_new_winner():
    g = np.arange(7)
    owner = np.array([0,0,0,3,3,5,5])
    votes = dict(x=np.array([1,3,4]),y=np.array([2,4,5]),novel=np.array([1,0,1],bool))
    assert require_new(g,votes,owner).tolist()==[0,0,0,3,4,5,6]


def test_no_search_uses_matched_ablation():
    item = dict(endpoint="a",precision=.8,recall=.7,f1=.75,vs_selected_delta_precision=.1,
                vs_selected_delta_recall=.12,vs_selected_delta_f1=.1)
    before = {("targeted.drop.only.margin","a"):dict(precision=.75,recall=.8,f1=.77)}
    assert contrast(item,"mutual.drop.only.margin.all",before)["vs_no_relay_f1"]==pytest.approx(-.02)
    assert contrast(item,"mutual.drop.only.margin.new",before)["vs_no_relay_f1"]==.1
