import pytest

from copy_official import audit, verify


def test_official_checks_all_axes_and_conversion_counts():
    axes = dict(precision=.66, recall=.55, f1=.6)
    before = {k:axes.copy() for k in audit.ENDPOINTS}
    after = {k+" F":axes.copy() for k in audit.ENDPOINTS}
    summary = dict(policy="no_large", sha="original", delivered_pairs="21")
    stage = dict(freeze="original", source="table", total=21, retained=21, pair_sha="submitted")
    def compare():
        return list(verify(summary,before,"table",stage,after,1,1))

    assert len(compare()) == 3
    stage["retained"] = 20
    with pytest.raises(ValueError):
        compare()
    stage["retained"] = 21
    after["VGNC F"]["recall"] = .54
    with pytest.raises(ValueError):
        compare()
