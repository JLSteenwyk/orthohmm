import pytest
import representation_audit as audit


def test_stage_identity_and_order():
    keys = audit.study.PARTS
    a = dict(raw="a",recovery="b",**{k:k for k in keys})
    b = dict(a,edges="new",partition="another",calls="another",raw="c")
    r = dict(kind="genes",changed_bytes=1,**{k:int(a[k]!=b[k]) for k in keys})
    assert audit.change(a,b,r)==("edges",1,1)
    with pytest.raises(ValueError,match="scientific identity"):
        audit.change(a,b,dict(r,calls=0))
    assert audit.change(a,dict(a,raw="d"),dict(r,edges=0,calls=0,partition=0))==("bytes_only",0,0)


def test_fingerprint_fields():
    data = dict(mode="seq",arm="recovery",files=8,recovery="NA",**{k:"NA" for k in audit.study.PARTS})
    data.update({k:"c"*64 for k in ("raw","edges","partition","hits","calls")})
    audit.fingerprint(data)
    with pytest.raises(ValueError,match="fingerprint"):
        audit.fingerprint(dict(data,mode="phy"))
