import numpy as np
import pytest
import cold_recovery as cold


def test_signature_distinguishes_order_and_precision():
    a = np.array([1,2],np.int32)
    b = np.array([2.0],np.float64)
    assert cold.fingerprint([a,b])!=cold.fingerprint([b,a])
    assert cold.fingerprint([a,b])!=cold.fingerprint([a,b.astype(np.float32)])
    c = np.array([1,0,2,0],np.int32)
    assert cold.fingerprint([a,b])==cold.fingerprint([c[::2],b])


def test_probe_rejects_drift(monkeypatch):
    values = iter(["a","a","b"])
    monkeypatch.setattr(cold,"probe",lambda *args:([("total",1.,1.)],next(values)))
    with pytest.raises(ValueError,match="Changed candidates"):
        cold.profile(None,None,1,"arm")
