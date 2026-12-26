import pytest
import transfer_yeast as t


def test_strict_eligibility():
    r = [dict(taxa=n, eligible="True", needs_review="False", pairs="4", active="2",
              minimum="0", subset_precision_declines="0") for n in (20, 48)]
    assert t.allowed("R368", r)
    assert not t.allowed("R368", r[:1] * 2)
    for k, v in (("pairs", 3), ("active", "1"), ("minimum", "-1e-8"),
                 ("subset_precision_declines", 1), ("needs_review", "True")):
        assert not t.allowed("R368", [r[0], dict(r[1], **{k: v})])
    s = [dict(taxa=n, endpoint=ep, passed="True", preserves="True", attempted="60", pairs="4", tp=1)
         for n in (12, 20) for ep in ("native", "ancestral")]
    assert t.allowed("R385", s)
    assert not t.allowed("R385", s[:2] * 2)
    for k, v in (("pairs", 3), ("tp", 0), ("passed", "False"), ("attempted", 59), ("preserves", "False")):
        assert not t.allowed("R385", [*s[:3], dict(s[-1], **{k: v})])
    with pytest.raises(ValueError):
        t.allowed("other", s)


def test_blocked_prediction_does_not_use_transfer_data(monkeypatch):
    monkeypatch.setattr(t, "source", lambda folder, stamp: {})
    monkeypatch.setattr(t, "rows", lambda path: iter(()))
    monkeypatch.setattr(t, "project", lambda *args: pytest.fail("unapproved prediction"))
    for label in t.PRIOR:
        with pytest.raises(ValueError, match="Not eligible"):
            t.run(label, "never", "unused")
