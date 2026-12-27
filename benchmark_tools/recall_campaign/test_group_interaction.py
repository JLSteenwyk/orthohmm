import pytest
from group_interaction import check


def test_combined_only_constraint():
    items = [dict(configuration="native",arm="recovery",endpoint="VGNC",unit="VGNC",
                  tp="3",fp="1",fn="4",forced_negative=int(m==7),additional_negative=int(m==7),
                  additional_positive=0,negative_already_called=0,preserved=m,mask=str(m)) for m in (1,3,5,7)]
    assert check(items,None,1)[-1]["additional_negative"]==1
    for bad in (items[:-1], items[::-1][:-1], [dict(items[0],preserved=8)]+items[1:],
                [dict(r,configuration="OrthoHMM2-Seq") for r in items]):
        with pytest.raises(ValueError):
            check(bad,None,1)
