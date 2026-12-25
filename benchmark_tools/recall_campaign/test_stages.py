import numpy as np

from tree_layers import lineage_layers
from stages import direct_support
from reference import Reference


def test_postorder_tree_distinguishes_root_and_internal_duplication():
    def nodes(mapping):
        return [
            ("x", "a", "G", "leaf", "A", "", "a", "", "", "", "", ""),
            ("x", "b", "G", "leaf", "B", "", "b", "", "", "", "", ""),
            ("x", "G", "R", "speciation", "S0001", "", "a,b", "speciation", "high", "0", "false", ""),
            ("x", "c", "R", "leaf", "A", "", "c", "", "", "", "", ""),
            ("x", "R", "", "duplication", mapping, "", "a,b,c", "duplication", "medium", "1", "true", ""),
        ]
    for text, expected in (("S0000", [0, 0, 2]), ("S0001", [0, 0, 0])):
        v = np.zeros(3, np.int64)
        g = np.arange(3)
        i, members = lineage_layers(nodes(text), dict(a=0, b=1, c=2), np.array([0, 1, 0]), v, 0, g)
        assert i == 2 and members == {0, 1, 2}
        assert (v[:2] % 8).tolist() == [1, 3]
        assert g.tolist() == expected


def test_direct_opportunity_not_called_without_scoring():
    ref = Reference("OrthoBench", [("r", 0, 1, True, False)], np.array([0, 1]))
    trace = dict(x=np.array([0, 1]), y=np.array([1, 0]), rank=np.array([101, 0]), raw=np.array([70, 90]),
        found=np.array([-1., -1.]), threshold=np.array([np.inf, np.inf]), winner=np.array([False, False]),
        shared=np.array([6, 2]), usable=np.array([6, 1]), evalue=np.array([1e-15, 1e-20]))
    support = direct_support(ref, trace)
    assert support["shortlist"][0] and support["would_pass"][0]
    assert not support["selected"][0] and not support["edge"][0] and not support["significant"][0]
