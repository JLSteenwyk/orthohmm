import pytest
from guide_review import changes,summarize


def test_guides_report_both_changes():
    r = changes({1,2,3},{1,4,5,6},{1,2,4,5})
    assert r["new_tp"]==2 and r["lost_tp"]==1 and r["new_fp"]==r["removed_fp"]==1
    assert r["d_tp"]==1 and r["d_fp"]==0
    item = dict(taxa=7,condition="turnover",baseline="sequence",**r)
    group = [dict(item,seed=i) for i in (1,2)]
    result = list(summarize(group))
    assert len(result)==3 and all(s["passes"] for s in result)
    group[0]["d_precision"] = -.9
    assert not any(s["passes"] for s in summarize(group))
    with pytest.raises(ValueError):
        list(summarize(group+group))
