import pytest
from coverage_audit import merge


def sample(used, missed):
    return dict(executed_lines=used, missing_lines=missed, excluded_lines=[],
               summary={"num_statements":len(used)+len(missed)})


def test_coverage_union_is_per_source_line_not_line_count():
    a = sample([1, 2], [4, 5])
    b = sample([2, 5], [1, 4])
    assert merge([("main",a), ("main",b)]) == {"main":(3,4)}
    with pytest.raises(ValueError,match="definition"):
        merge([("main",a), ("main",sample([1, 2],[4, 6]))])
