import numpy as np
import pytest

from panel import ENDPOINTS, aggregate, rank
from aggregate_stability import OURS, METRICS, build, draws, evaluate, frame, summarize


def test_ties_peer_dominance_and_different_means():
    x = np.array([[.8, .8, .9], [.9,.9,.8], [.7,.7,.8], [.1,.1,.1], [.2,.2,.1]])
    v, p = summarize(x)
    assert p.tolist() == [True, True, True]
    for a in range(3):
        raw = {str(k): {e:(1,1,x[i,k]) for i,e in enumerate(ENDPOINTS)} for k in range(3)}
        expected = aggregate(raw)[str(a)]
        assert v[a].tolist() == pytest.approx([expected[key] for key in METRICS])
        assert v[a,3] == pytest.approx(np.mean([rank(row,row[a]) for row in x]))
    x[1,2] = .9
    f = np.stack([x,x])
    assert summarize(f)[1].tolist() == [[False,False,True]]*2
    f[0,0,0] = np.nan
    with pytest.raises(ValueError):
        summarize(f)


def test_swisstrees_removal_uses_remaining_denominator_and_rounded_means():
    data = np.array([[[3,1,0]], [[8,1,2]], [[0,2,10]]], float)
    results = evaluate("SwissTrees", data, np.ones(3), np.array([[1,0,0],[1,0,1]]))
    p, r = np.round([5/8,5/7], 8)
    assert results[0,0] == 2*p*r/(p+r)
    p, r = np.round([(5/8+2/6)/2,(5/7+2/14)/2], 8)
    assert results[1,0] == 2*p*r/(p+r)
    with pytest.raises(ValueError):
        evaluate("TreeFam-A",data,np.ones(3),np.ones((1,3)))
    with pytest.raises(ValueError):
        evaluate("SwissTrees",data,np.ones(3),np.zeros((1,3)))


def test_draws_have_distinct_reproducible_streams():
    def sample():
        seq = np.random.SeedSequence(61126)
        return np.stack([np.concatenate(list(draws(child, 8, 503))) for child in seq.spawn(3)])
    a = sample()
    assert np.array_equal(a, sample())
    assert not np.array_equal(a[0], a[1])
    assert a.shape == (3,503,8)
    assert (a.sum(axis=2)==8).all()


def test_changed_competition_keeps_same_reference_and_fixed_axes():
    names = ["peer"] + list(OURS)
    extra, data = [], []
    base = np.full((2,5,3), .123)
    for j in [0,2,4]:
        e = ENDPOINTS[j]
        for i in range(2):
            for k in names:
                record = dict(endpoint=e, configuration=k, index=i, tp=1+i, fp=.5, fn=1-i, weight=1)
                data.append(record)
                if k in OURS:
                    extra.append({**record, "tp":i, "fn":2-i})
        c,w = frame(e,data,extra,names)
        full = evaluate(e,c,w,np.ones((1,2)))[0]
        base[0,j,:] = full[[0,3,4]]
        base[1,j,:] = full[:3]
    paths, leave = build(names,base,data,extra,52)
    assert paths.shape == (52,2,5,3)
    assert (paths[:,:,1::2,:]==.123).all()
    assert (paths[:,0,:,0]==paths[:,1,:,0]).all()
    assert (paths[:,0,::2,1]<paths[:,1,::2,1]).all()
    assert all(x.shape==(2,2,3,4) for x in leave.values())
    extra[0]["weight"]=3
    with pytest.raises(ValueError):
        build(names,base,data,extra,52)
