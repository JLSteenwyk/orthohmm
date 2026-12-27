import pytest

import functional_channels as view


def test_indirect_native_and_unscored_terms():
    values = [("none","hmm_complement",4,3,1.5),("native_medium","none",3,1,.55),
              ("native_high","native_high",1,1,.8),("none","native_medium",3,0,0)]
    data,cells = {},[]
    for i,(a,b,n,s,v) in enumerate(values):
        ref = dict(expanded=a,recovery=b,submitted=n,directions="0")
        data[i] = ref
        for arm in ("expanded","recovery"):
            if s and ref[arm]!="none":
                cells.append(dict(**ref,n=s,total=v,arm=arm))
    u,left,removed = view.terms(data,cells,"expanded","recovery",-1)
    v,right,added = view.terms(data,cells,"recovery","expanded",1)
    assert u==v==.8 and left==right==1
    assert removed[0]["contribution"]==pytest.approx(.125)
    assert added[0]["contribution"]==pytest.approx(-.225)
    assert added[1]["mean"] is None and added[1]["contribution"]==0
    assert sum(r["contribution"] for r in removed+added)==pytest.approx((1.5+.8)/4-(.55+.8)/2)


def test_missing_deterministic_shared_calls_and_fas_samples():
    arms = view.ARMS
    key = ("within","native_high","native_high","2")
    row = dict(zip(view.KEY,key),submitted=4)
    rows = [dict(**row,arm=a,n=1,total=.8,mask=1<<i) for i,a in enumerate(arms)]
    for metric in ("FAS","GO"):
        numbers = {(a,metric):dict(n=1,mean=.8) for a in arms}
        pairs = {(metric,a,b):dict(both=0,changed=0) for a,b in view.combinations(arms,2)}
        if metric=="FAS":
            view.sample(rows,{key:row},numbers,pairs,metric)
        else:
            with pytest.raises(ValueError,match="deterministic"):
                view.sample(rows,{key:row},numbers,pairs,metric)
    rows[0]["mask"] = 3
    with pytest.raises(ValueError,match="Missing"):
        view.sample(rows,{key:row},numbers,pairs,"GO")
