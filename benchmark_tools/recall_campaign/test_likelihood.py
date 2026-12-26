import pytest
from likelihood import assign, select


def test_inventory_sampling_fixed_bypass_and_shards():
    rows = [dict(active=i>0, source="A", index=i, cells=i*i//20) for i in range(1+43)]
    a = list(assign(rows))
    assert a[0]["band"] == -1 and not a[0]["pilot"]
    assert {r["band"] for r in a if r["pilot"]} == set(range(20))
    assert sum(r["pilot"] for r in a) == 20
    b = list(assign(list(reversed(rows))))
    assert a == list(reversed(b))
    remaining = [r["index"] for i in range(5) for r in select(a, i, 5)]
    assert sorted(remaining) == [r["index"] for r in a if r["active"] and not r["pilot"]]
    with pytest.raises(ValueError):
        list(assign(rows[:3]))
    with pytest.raises(ValueError):
        list(assign(rows + rows[:1]))
    with pytest.raises(ValueError):
        select(a, 3, 3)
