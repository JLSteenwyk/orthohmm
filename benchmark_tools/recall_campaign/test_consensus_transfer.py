import pytest

from consensus_transfer import summarize


def row(tag,seed,active=1,p=0.,f=.01):
    return dict(experiment=tag,condition="x",seed=seed,added=active,precision=.9,recall=.8,
                f1=.85,d_tp=active,d_fp=0,d_precision=p,d_recall=.01,d_f1=f)


def passed(data):
    return {r["experiment"] for r in summarize(data) if r["qualified"]}


def test_gate():
    base = [row(k,i) for k in ("C","N","CN") for i in range(2)]
    assert passed(base)=={"CN"}
    assert not passed(base[:-1]+[row("CN",1,p=-1e-10)])
    assert not passed(base[:-1]+[row("CN",1,f=-.006)])
    assert not passed([row("C",0,0),row("N",0),row("CN",0)])
    with pytest.raises(ValueError,match="paired"):
        passed(base[:-1])
