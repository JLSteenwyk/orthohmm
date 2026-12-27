import pytest
from dropout_contrast import paired, BASE


def record(tp,fp):
    p,r = (10+tp)/(11+tp+fp),(10+tp)/20
    rec = {BASE+"retained_tp":"10",BASE+"retained_fp":"1",BASE+"added_tp":tp,BASE+"added_fp":fp}
    for key,v,control in (("precision",p,10/11),("recall",r,.5),("f1",2*p*r/(p+r),20/31)):
        rec[key] = v
        rec[BASE+"delta_"+key] = v-control
    return rec


def test_pairing_counts_without_nesting():
    a,b = record(2,0),record(1,1)
    pair = paired(a,b)
    assert pair["change_added_tp"]==-1 and pair["change_added_fp"]==1
    assert pair["change_recall"]<0 and pair["change_precision"]<0
    b[BASE+"retained_fp"] = "2"
    with pytest.raises(ValueError,match="Unmatched control"):
        paired(a,b)
    a = record(0,0)
    a[BASE+"delta_recall"] = .02
    with pytest.raises(ValueError,match="Unmatched score"):
        paired(a,record(1,1))
