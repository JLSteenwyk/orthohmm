from types import SimpleNamespace

import numpy as np
import pytest

from ceiling import admissible, bound, connectivity, forced_seq, rec, split_possible
from reference import Reference
from scores import Outcome


def test_paths_allow_transitivity_but_block_crossing_split_trees():
    g = np.arange(6)
    intact = np.array([True, True, True, True, True, False])
    sizes = np.ones(6, int)
    links = rec.evidence.Links(np.array([0, 1, 2, 3, 4]), np.arange(1, 6),
          np.ones(5), np.array([.15, .16, .14, .17, .32]), np.ones(5), np.ones(5, bool))
    empty = np.empty(0, int)
    plan = SimpleNamespace(phylogenetic=True, lengths=100*sizes, links=links,
                           copies=(empty, empty, np.empty((0, 5))))
    cc = connectivity(plan, g, intact, sizes, sizes, True)
    assert cc[0] == cc[2] and cc[2] != cc[3] and cc[3] == cc[4] and cc[4] != cc[5]
    unfiltered = connectivity(plan, g, intact, sizes, sizes, False)
    assert unfiltered[0] == unfiltered[4] != unfiltered[5]


def test_copy_subgraph_and_multiblock_species_overlap():
    g = np.arange(6)
    sizes, _, masks = rec.composition(g, np.array([65, 0, 65, 70, 68, 77]))
    isolated = g > 2
    result = admissible(np.array([0, 0, 1, 3, 3]), np.array([1, 2, 3, 4, 5]),
                        g, np.ones(6, bool), sizes, masks, isolated, np.array([0, 1, 2, 3, 3, 4]))
    assert result.tolist() == [True, False, False, True, False]


def test_copy_count_is_an_optimistic_upper_bound_on_split_eligibility():
    labels, rich, sizes = np.array([0, 0, 1]), np.array([5, 5, 10]), np.array([10, 10, 19])
    assert not split_possible(labels, sizes, rich, 9).any()
    split = split_possible(labels, sizes, rich, 10)
    assert split.tolist() == [True, True, False]
    fp = {(4, 1, 0), (4, 2, 3)}
    r = SimpleNamespace(macro=False)
    assert forced_seq(r, fp, np.array([0, 0, 2, 2]), split) == {(4, 2, 3)}


def test_oracle_fails_closed_if_a_recovered_true_pair_is_excluded():
    ref = Reference("Three Kingdoms", [(0, 0, 1, True, False), (0, 1, 2, True, False)],
                    np.array([0, 1, 2]))
    old = Outcome(ref, pred=np.array([True, False]), fp=set())
    actual = Outcome(ref, pred=np.array([True, True]), fp=set())
    g = np.array([0, 0, 1])
    with pytest.raises(ValueError, match="valid bound"):
        bound(ref, old, actual, old, g, np.zeros(2, bool), None, "phy", "test")
    b = bound(ref, old, actual, old, g, np.array([False, True]), None, "phy", "test")
    assert b["room_f1"] == 0 and b["unreachable_tp"] == 0
