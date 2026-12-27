import numpy as np
import pytest

import recall_points as points


def test_signed_mass_and_control_losses():
    # A hit followed by loss, a recovery, plus partial agreement.
    data = np.array([[[5,2,3,1],[7,0,4,1]], [[6,4,0,0],[0,0,4,2]]])
    delta = points.with_total(points.effects(data))
    np.testing.assert_array_equal(delta[0], [[-4,-1],[7,-4],[3,-5]])
    np.testing.assert_array_equal(delta[1], [[0,4],[0,-4],[0,0]])
    n = data.sum(axis=(1,2))
    coef,bias = points.scale("OrthoBench",n,np.array([1.,0.5]),np.array([[1,1],[0,2]]))
    np.testing.assert_allclose(coef,[[1/31,.5/31],[0.,1/16]])
    assert not bias.any()
    np.testing.assert_allclose(coef@delta[:,-1,0],[3/31,0])
    lo,hi = points.intervals("OrthoBench",n,np.array([1.,0.5]),delta,1000)
    np.testing.assert_allclose([lo[-1,0],hi[-1,0]],[0.,3/23])


def test_additive_smoothing_is_not_a_new_recovery():
    n = np.array([6,16])
    sample = np.array([[1,1],[0,2]])
    coef,bias = points.scale("SwissTrees",n,np.ones(2),sample)
    np.testing.assert_allclose(coef,[[.05,.025],[0,.05]])
    np.testing.assert_allclose(bias,[.15,.1])
    tp = np.array([4,16])
    np.testing.assert_allclose(coef@tp+bias,[.75,.9])
    assert points.intervals("TreeFam-A",np.array([90]),np.ones(1),np.zeros((1,9,2)))[0,0,0] is None


@pytest.mark.parametrize("error",["origin","units","zero","duplicates"])
def test_rejects_incomplete_or_duplicated_counts(error):
    rows = [dict(index="0",reason="control_hit",both="1",oh_only="0",of_only="1",neither="0")]
    origins = [dict(reason=k,misses=0,recovered=0) for k in points.REASONS[1:]]
    if error=="origin":
        origins.pop()
    elif error=="units":
        rows[0]["index"]="2"
    elif error=="zero":
        rows[0]["both"]=rows[0]["of_only"]="0"
    else:
        rows.extend(rows)
    with pytest.raises(ValueError):
        points.assemble(rows,origins)
