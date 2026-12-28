import pytest

from tree_order_worker import reorder


def test_preserve_tokens_alignment_and_wrapping():
    labels = {"g1": "a", "g0": "b"}
    data = b">g1\nA-\nDH\n>g0\nL-NQ\n"
    assert reorder(data, labels, ["a", "b"]) == data
    assert reorder(data, labels, ["b", "a"]) == b">g0\nL-NQ\n>g1\nA-\nDH\n"
    for altered in (data[:-1], data+data, data[1:], data.replace(b"L-NQ", b"")):
        with pytest.raises(ValueError):
            reorder(altered, labels, ["b", "a"])
    with pytest.raises(ValueError):
        reorder(data, labels, ["a", "a"])
