import pytest
from substrate_report import ENDPOINTS,aggregate,counterfactual,metrics,expanded


def test_exact_export():
    row = {"f1":"0.6"}
    padded = expanded("ob","counterfactual",row)
    assert padded==dict(dataset="ob",f1="0.6",tn="NA",fpr="NA")
    assert "tn" not in expanded("qfo","counterfactual",row)
    assert "tn" not in expanded("three","bounds",row)
    with pytest.raises(ValueError):
        expanded("three","counterfactual",dict(tn="0"))


def test_distinct_axes():
    data = dict(zip(ENDPOINTS,[1.,.9,.9,.6,.8]))
    m = metrics(data)
    assert m["five"]==pytest.approx(.84) and m["balanced"]==pytest.approx(2.6/3)
    assert m["primary"]==pytest.approx(2.8/3)
    items = [dict(endpoint=k,f1=v,guide="oh",rule="reference",delta_precision=-.001 if v<.8 else 0,
                  delta_recall=0) for k,v in data.items()]
    result = counterfactual(items,"oh","reference")
    assert result["precision_losses"]==ENDPOINTS[3] and result["recall_losses"]=="none"
    assert aggregate(items,"all","f1",data)["insufficient"]=="none"
    with pytest.raises(ValueError):
        aggregate(items+[items[0]],"all","f1",data)
    with pytest.raises(ValueError):
        counterfactual(items[:-1],"oh","reference")
    with pytest.raises(ValueError):
        metrics({})
