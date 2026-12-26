import numpy as np
import pytest
from track_panel import order,lock,CHOICE,REC,membership,study


def test_order_ignores_real_endpoints():
    data = dict(declines=2,worst_dp=-.001,mean_d_f1=.02,experiment="b")
    assert order(dict(data,declines=1))<order(dict(data,worst_dp=-.00001))
    assert order(dict(data,worst_dp=0))<order(dict(data,mean_d_f1=.99))
    assert order(dict(data,mean_d_f1=.03))<order(data)


def test_closure_cost_is_not_number_of_native_calls():
    g = np.array([0,1,1,0])
    full = study.Cover(g,np.array([1,11]))
    assert membership(full,g)["n"].tolist()==[4]


@pytest.mark.skipif(not (REC/"results/R378-exposed/verified.json").exists(),reason="needs R378 evidence")
def test_frozen_development_choice():
    arms,policy = lock()
    assert policy["winner"]==CHOICE and CHOICE in arms and len(arms)==31
