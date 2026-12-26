import pytest
import track_replication as study


def test_no_selection_on_fresh_results():
    assert len(study.lock())==len(study.POLICY)
    cases = [study.design(n,k) for n in study.SIZES for k in study.BLOCKS]
    assert len({key for key,seeds in cases})==6
    assert len({v for key,seeds in cases for v in seeds})==60
    with pytest.raises(ValueError):
        study.design(12,3)
    with study.study(1):
        assert study.generator.design(20)==study.design(20,1)
    a,b,c = [study.winner(p) for p in ("R378_screen.tsv","R379_screen.tsv","R380_scores.tsv")]
    assert not study.qualify(a,b,c[1:]+[c[-1]])
    assert not study.qualify(a,[dict(b[0],min_dp=-.00001)],c)
