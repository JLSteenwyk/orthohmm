import pytest
from track_development import contrasts


def test_only_mean_passes_are_not_uniform_success():
    a = dict(experiment="x",stage="dev",condition="c",seed=0,precision=.8,d_precision=-.02,
             recall=.9,d_recall=.01,f1=.85,d_f1=.001,added_tp=4,added_fp=1)
    b = dict(a,seed=1,d_precision=.03,added_fp=0)
    ab, = contrasts([a,b])
    assert ab["adheres"] and ab["n"]==2 and ab["declines"]==1
    assert ab["added_tp"]==8 and ab["added_fp"]==1
    assert not next(contrasts([a]))["adheres"]
    with pytest.raises(ValueError):
        list(contrasts([a,a]))
