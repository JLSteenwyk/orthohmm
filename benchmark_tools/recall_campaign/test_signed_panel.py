import pytest
from signed_panel import selected,sealed,adjust


def test_fixed_choice():
    passing = [dict(experiment=k,advance="True",mean_F1=v) for k,v in zip("abc",(".6",".7",".7"))]
    assert selected(passing,passing)=="b"
    assert selected(passing,passing[:1])=="a"
    with pytest.raises(ValueError):
        selected(passing,[])
    assert adjust({"T":{},"G":{}})["T"]["TOTAL_LINEAGES"]=="24"
    assert "screen_signed.py" in sealed()
