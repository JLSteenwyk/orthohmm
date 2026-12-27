import pytest

import raw_compare as r


def metric():
    return dict(tp="34",fp="5",fn="11",precision=str(34/39),recall=str(34/45),f1=str(68/84))


def test_verify_counts_not_just_rates():
    with pytest.raises(ValueError,match="raw"):
        r.errors(metric(),{**metric(),"tp":"35"})
    with pytest.raises(ValueError,match="Invalid"):
        r.errors(metric(),{**metric(),"recall":"nan"})


def test_prior_panel_precision_and_arithmetic_tolerance_are_distinct():
    record = metric()
    p,q,f = (float(record[k]) for k in r.direct.RATES)
    maximum,delta = r.errors(record,record,(p,q,f+5e-12))
    assert maximum==0 and 1e-12<delta<1e-11
    with pytest.raises(ValueError,match="reported"):
        r.errors(record,{**record,"f1":f+5e-12})
    with pytest.raises(ValueError,match="reported"):
        r.errors(record,record,(p,q,f-2e-11))


def test_preserved_totals_cannot_hide_family_change():
    source = [dict(index=str(i),tp=i,fp=18-i,fn=1,weight=1.) for i in range(18)]
    values = [[x[k] for k in ("tp","fp","fn","weight")] for x in source]
    report = dict(counts_sha=r.direct.sufficient(values))
    assert r.check_unit("SwissTrees",source[::-1],report)==18
    for k in ("weight","fp","tp","fn"):
        altered = [x.copy() for x in source]
        a,b = altered[6],altered[7]
        a[k]+=0.5
        b[k]-=0.5
        with pytest.raises(ValueError,match="differ"):
            r.check_unit("SwissTrees",altered,report)
    with pytest.raises(ValueError,match="Incomplete"):
        r.check_unit("SwissTrees",source[:-1]+[source[0]],report)


def test_negative_universe_is_endpoint_specific():
    data = r.records("R828_labels")
    assert r.populations(data)["VGNC"]==(1,23934,None)
    altered = [x.copy() for x in data]
    tree, = (x for x in altered if x["endpoint"]=="TreeFam-A")
    tree["negative"]=int(tree["negative"])+1
    with pytest.raises(ValueError,match="totals"):
        r.populations(altered)
