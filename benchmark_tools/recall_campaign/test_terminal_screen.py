import pytest

from terminal_screen import gate


def test_gate():
    base = dict(experiment="trial",mode="phy",precision=.9,recall=.9,f1=.9,
             joins=1,added=1,d_tp=1,d_fp=0,d_precision=0,d_recall=.02,d_f1=.01,
             additional_affected=1,d_affected=.02)
    cases = [dict(base,condition=c,context=k,seed=i) for c in ("baseline","divergent")
             for k in ("clean","censored") for i in range(9 if c=="divergent" else 10)]
    assert gate(cases)[1][0]["advance"]
    cases[0].update(d_precision=-1e-8)
    assert not gate(cases)[1][0]["advance"]
    cases[0].update(d_precision=0)
    cases[-1].update(d_affected=.01)
    assert not gate(cases)[1][0]["advance"]
    with pytest.raises(ValueError):
        gate(cases[:-1])
