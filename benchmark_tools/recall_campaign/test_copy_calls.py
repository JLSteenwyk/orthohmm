import pytest

from copy_calls import movement


def test_new_eligible_pair_is_not_an_ortholog_without_reconciliation():
    after = dict(events={1,2,5,6}, root_only={1,2,5}, delivered={1,5})
    rows = {r["region"]:r for r in movement({1,2,3,4}, {1,2,5,6}, {1,2,3}, after)}
    assert rows["joint"]["removed"] == rows["lost"]["removed"] == 1
    assert rows["new"]["added"] == rows["new"]["root_only"] == 1
    assert rows["new"]["events"] == rows["new"]["eligible"] == 2
    assert sum(r["retained"] for r in rows.values()) == 1
    with pytest.raises(ValueError):
        list(movement({1},{1},{1},after))
