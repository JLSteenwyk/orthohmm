import pytest
from observer_boundary import failure, ERROR


def test_only_the_proven_partial_attempt():
    expected = [{"edges":i} for i in range(4)]
    metrics = dict(status="failed",error=ERROR)
    log = "".join(f"stock pass {row}\n" for row in expected)+"in _leaders\n"+ERROR+"\n"
    assert failure(log,metrics,expected) == expected
    with pytest.raises(ValueError,match="graph"):
        failure(log,metrics,expected[::-1])
    with pytest.raises(ValueError,match="outcome"):
        failure(log,dict(metrics,status="complete"),expected)
