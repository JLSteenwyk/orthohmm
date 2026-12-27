from itertools import product

import numpy as np
import pytest

import copy_joint as j


def test_constant_joins_cancel_in_interactions():
    data = {(p,k):np.full(3,.01*i+.02*t) for (i,p),(t,k) in
            product(enumerate(j.CELLS),enumerate(j.STAGES))}
    terms = dict(j.terms(data,j.CELLS))
    for p in j.CELLS:
        np.testing.assert_allclose(terms["within",p,"join"],.04)
        np.testing.assert_allclose(terms["within",p,"root_by_join"],0.,atol=1.e-14)
    np.testing.assert_allclose(terms["across","recovery","large"],0.,atol=1.e-14)


@pytest.mark.parametrize("sign",(-1,1))
def test_three_factor_interaction_and_averaged_effects(sign):
    data = {(p,k):np.zeros((4,3)) for p,k in product(j.CELLS,j.STAGES)}
    data["neither","full"][:] = sign
    terms = dict(j.terms(data,j.CELLS))
    for name in ("root","join"):
        np.testing.assert_allclose(terms["within","neither",name],sign/2)
    for name in ("medium","large"):
        np.testing.assert_allclose(terms["across","recovery",name],sign/2)
    np.testing.assert_allclose(terms["across","recovery","interaction"],sign)
    np.testing.assert_allclose(terms["across","base","interaction"],0.)


def test_partial_cells_do_not_impute_interactions():
    cells = j.CELLS[:2]
    data = {(p,k):np.ones(3) for p,k in product(cells,j.STAGES)}
    assert {m for s,k,m in dict(j.terms(data,cells)) if s=="across"}=={"no_medium"}


def test_original_join_destinations_do_not_double_count():
    row = dict(original_joins=3,original_in_base=1,original_in_root=2,original_in_extra=1,
               new_joins=2,original_in_full=3,policy="no_large")
    j.verify_overlap(row,3,2)
    for key,value in [("original_in_full",2),("new_joins",9),("original_in_base",3),
                      ("original_in_extra",-1),("policy","observed")]:
        with pytest.raises(ValueError):
            j.verify_overlap(dict(row,**{key:value}),3,2)


def test_require_true_and_false_added_pairs():
    row = dict(retained_tp=3,retained_fp=1,added_tp=2,added_fp=0,lost_tp=1,removed_fp=1,
               marginal_precision=1.,delta_precision=.11,delta_recall=.12,delta_f1=.11)
    a = dict(tp=4,fp=2,precision=.6,recall=.6,f1=.6)
    b = dict(tp=5,fp=1,precision=.71,recall=.72,f1=.71)
    j.verify_transition(row,a,b)
    for k in ("lost_tp","added_fp","retained_tp","marginal_precision","delta_recall"):
        with pytest.raises(ValueError):
            j.verify_transition(dict(row,**{k:3.1 if k!="retained_tp" else 5}),a,b)


def test_swiss_bootstrap_pairs_identical_cells_and_retains_all_units():
    cells = j.CELLS[:2]
    items = [dict(policy=p,stage=k,unit=str(i),tp=6,fp=0,fn=0) for p,k,i in
             product(cells,j.STAGES,range(18))]
    scores = {(p,"SwissTrees",k):dict(tp=108,fp=0,fn=0,precision=.8,recall=.8,f1=.8)
              for p,k in product(cells,j.STAGES)}
    bounds = dict(j.swiss(scores,cells,items,100))
    assert bounds and all(d["low"] == d["high"] == 0 for d in bounds.values())
    with pytest.raises(ValueError):
        list(j.swiss(scores,cells,items[:-1],100))
    items[0]["fn"] = 1
    with pytest.raises(ValueError):
        list(j.swiss(scores,cells,items,100))
