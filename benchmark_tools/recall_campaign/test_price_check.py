from itertools import product
from price_check import coordinates
import pytest


def test_frontier_members_by_pairwise_comparison():
    for order in product(range(3), repeat=6):
        items = {k:dict(cost=order[k], value=order[k+3]) for k in range(3)}
        expected = {}
        for k, x in items.items():
            a,b=x["cost"],x["value"]
            if not any(y["cost"] <= a and y["value"] >= b and
                       (y["cost"], y["value"]) != (a, b) for y in items.values()):
                expected.setdefault((a, b), set()).add(k)
        assert coordinates(items, "value") == expected


def test_excludes_rounding():
    import price_check as check
    with pytest.raises(ValueError):
        check.same({"rate":"0.70"},rate=.7000000000000001)
    check.same({"rate":"NA"},rate=None)
