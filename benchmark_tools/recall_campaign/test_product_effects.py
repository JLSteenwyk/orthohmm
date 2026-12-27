import numpy as np
import pytest
import product_effects as e


def test_path_counts():
    counts = {1:2,2:3,3:4,4:5,5:6,6:7,7:8}
    assert e.change(counts,2,4)==(15,11,7)
    data = [dict(mask=str(k),unit="u",tp=v,fp=1) for k,v in counts.items()]
    rows = [dict(unit="u",product=t,tp=n,fp=4,fn=35-n) for t,n in
            (("seq",20),("groups",22),("native",26))]
    units,totals = e.read_counts(rows,data,[dict(unit="u",positive=35)])
    assert units["native"]==[(26,4,9,1.)]
    assert totals["tp"]==counts
    data[0]["tp"]-=1
    with pytest.raises(ValueError,match="Unreconciled"):
        e.read_counts(rows,data,[dict(unit="u",positive=35)])


def test_resample(monkeypatch):
    monkeypatch.setattr(e,"REPS",40)
    one = [(2,2,4,1.)]*18
    result = e.bootstrap(one)
    assert np.allclose(result[:,0],.5) and np.allclose(result[:,1],.4)
    assert np.allclose(result[:,2],4/9)
    with pytest.raises(ValueError):
        e.bootstrap(one[1:])
