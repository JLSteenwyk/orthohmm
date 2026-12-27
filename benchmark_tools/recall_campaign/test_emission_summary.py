import pytest
import emission_summary as e


def test_balanced():
    source = e.records("R854_profiles")
    results = e.records("R855_paired")
    summary = list(e.verify(source,results))
    assert len(summary)==6
    for broken in [results[:-1],results+[results[0]],results[1:]+[dict(results[0],slot=2)],
                   [dict(results[0],seconds="nan")]+results[1:]]:
        with pytest.raises(ValueError):
            list(e.verify(source,broken))
    with pytest.raises(ValueError):
        list(e.verify([dict(source[0],reference="other")]+source[1:],results))
