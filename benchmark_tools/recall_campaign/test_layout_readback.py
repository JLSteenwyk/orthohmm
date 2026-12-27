import numpy as np
import pytest

from layout_readback import compare
import layout_digest as check
from layout_stages import audit


def test_position_matched_significance():
    raw = np.array([[2,80],[90,6]])
    archive = dict(row=np.array([0,1]),col=np.array([1,0]),
                   old=np.array([80,90]),new=np.array([80,95]),
                   norm=np.array([.8,.95]),evalues=np.array([1e-4,1e-6]))
    model = dict(choice=raw,norm=raw/100,values=np.array([[4,1e-5],[1e-6,4]]))
    row = compare(archive,model,raw)
    assert row["raw_diff"]==row["norm_diff"]==row["eval_diff"]==row["threshold_diff"]==1
    assert row["passed"]==2 and row["now"]==1
    archive.update(col=np.array([0,1]))
    with pytest.raises(ValueError,match="integer reference"):
        compare(archive,model,raw)
    archive.update(row=np.array([0,0]),col=np.array([1,1]))
    with pytest.raises(ValueError,match="Non-unique"):
        compare(archive,model,raw)


def test_digest_brackets_calculation(tmp_path):
    probe = check.DigestProbe(tmp_path,"reverse")
    probe.scale = np.array([1.,2.,3.])
    probe.fingerprint = check.w.work.parity.sha(probe.scale)
    probe.rebuild = probe.scale.copy().copy
    probe.witness("first","start")
    def step():
        probe.scale[1] = 0.
    with pytest.raises(ValueError,match="changed fingerprint"):
        probe.monitor(step,"block")()
    assert probe.rows[-1]["chunk"]==0 and probe.rows[-1]["boundary"]=="after"
    assert audit(probe.scale,probe.rebuild())==1
    with np.load(tmp_path/"differences.npz") as changes:
        assert changes["changed"].tolist()==[1]
        assert changes["expected"].tolist()==[2.]
        assert changes["observed"].tolist()==[0.]
        assert str(changes["reconstructed"])==probe.fingerprint
