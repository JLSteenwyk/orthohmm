import pytest

import tree_order as o


def test_alignment_reassignment_not_a_residue_change():
    left = dict(input=[("b", "AY-"), ("a", "ADE")], token={"g1":"a", "g2":"b"})
    right = dict(input=[("a", "ADE"), ("b", "AY-")], token={"g1":"b", "g2":"a"})
    assert o.cross(left, right) == b">g1\nAY-\n>g2\nADE\n"
    assert o.cross(right, left) == b">g1\nADE\n>g2\nAY-\n"
    for bad in (dict(right, token={"g1":"b", "g2":"c"}),
                dict(right, input=[("a", "ADD"), ("b", "AY-")])):
        with pytest.raises(ValueError):
            o.cross(left, bad)


def test_newick_orientation_does_not_change_split():
    taxa = {k:k.upper() for k in "abcd"}
    original = o.topology("((a,b),(c,d));", taxa, False)
    assert original == o.topology("(b,(d,c),a);", taxa, False)
    assert original != o.topology("(c,(a,d),b);", taxa, False)
