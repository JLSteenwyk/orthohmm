"""Scientific constraints on whole-family recovery and mixed-copy resolution."""
import numpy as np
import pytest

from orthohmm import family_recovery as rec
from orthohmm.reciprocal_cores import separate_cores


def evidence(sp, edges):
    x = [a for a, b, score in edges]
    y = [b for a, b, score in edges]
    scores = [score for a, b, score in edges]
    return rec.evidence.leaders(sp, (x + y, y + x, scores * 2))


def result(taxa, edges, *, previous=None, groups=None, final=None, phy=False, lengths=None):
    n = len(taxa)
    sp = np.asarray(taxa, np.int32)
    current = np.asarray(groups if groups is not None else range(n), np.int32)
    pre = current if previous is None else np.asarray(previous, np.int32)
    lens = np.full(n, 100, np.int32) if lengths is None else np.asarray(lengths, np.int32)
    plan = rec.RecoveryPlan.prepare(sp, pre, current, lens, evidence(sp, edges), phylogenetic=phy)
    return plan.recover(current if final is None else np.asarray(final, np.int32))


def test_partition_and_stable_materialization():
    for parts in ([], [[1, 0], [2, 3], [4]]):
        n = sum(map(len, parts))
        groups = rec.partition(parts, n)
        assert [list(i) for i in rec.members(groups)] == [sorted(a) for a in parts]
    for parts in ([[0], []], [[0], [0]], [[1]]):
        with pytest.raises(ValueError):
            rec.partition(parts, 2)


@pytest.mark.parametrize("taxa", [[], [0], [0, 0], [0, 1, 2]])
def test_no_evidence_no_changes(taxa):
    ids, copies = result(taxa, [])
    assert np.array_equal(ids, np.arange(len(ids)))
    assert not copies.any()


def test_large_gene_ids_with_and_without_jit():
    sp = np.zeros(70000, np.int32)
    sp[-1] = 1
    x = np.array([69998], np.int32)
    y = np.array([69999], np.int32)
    fallback = getattr(rec._single_copy, "py_func", rec._single_copy)
    for function in (fallback, rec._single_copy):
        with np.errstate(over="raise"):
            groups, recovered = function(sp, x, y, np.array([0]), True)
        assert groups[-2:].tolist() == [69998, 69998]
        assert recovered.sum() == 2


def test_incomplete_families_tie_at_upper_median():
    groups = np.array([0] * 4 + [1] * 5 + [2], np.int32)
    sp = np.array([0, 0, 0, 1, 0, 0, 1, 1, 2, 2], np.int32)
    lengths = np.array([20, 30, 30, 40] + [8] * 6)
    genes, mask = rec.representatives(groups, sp, lengths)
    assert genes.tolist() == [1, 2, 0]
    assert mask.tolist() == [[3], [3], [3]]


def test_transitive_union_cannot_reintroduce_a_second_copy():
    a = np.array([0, 1, 2, 0])
    b = np.array([1, 2, 3, 4])
    sizes = np.array([1, 1, 1, 1, 199])
    masks = np.array([[1, 0], [2, 0], [0, 1], [1, 0], [0, 4]], np.uint64)
    roots = rec._unite(a, b, sizes, masks)
    assert roots.tolist() == [0, 0, 0, 3, 4]


def test_multiple_words_for_many_species():
    genes = np.arange(130, dtype=np.int32)
    size, richness, masks = rec.composition(genes % 2, genes)
    assert size.tolist() == richness.tolist() == [65, 65]
    assert masks.shape == (2, 3)
    assert masks[:, -1].tolist() == [1, 2]
    assert not (masks[0] & masks[1]).any()


def test_never_rejoin_reconciled_fragments():
    g, _ = result([0, 1, 2, 3], [(0, 2, 9.)], groups=[0, 0, 1, 1], final=[0, 1, 2, 2], phy=True)
    assert g.tolist() == [0, 1, 2, 2]
    with pytest.raises(ValueError, match="crossed"):
        result([0, 1, 2], [], groups=[0, 1, 1], final=[0, 0, 1], phy=True)


def test_scattered_copies_need_dense_cross_support_after_phylogeny():
    edges = [(0, 1, 5.), (1, 2, 4.), (2, 3, 3.)]
    taxa = [1, 0, 3, 2]
    for phy in (False, True):
        ids, copies = result(taxa, edges, previous=[0] * 4, phy=phy)
        assert ids.tolist() == ([0, 0, 0, 3] if phy else [0] * 4)
        assert copies.tolist() == [True] * 3 + [not phy]
    # Closing the cycle doubles cross-component support, with no shared
    # third-species witness that could change the priority of an edge.
    ids, copies = result(taxa, edges + [(3, 0, 2.)], previous=[0] * 4, phy=True)
    assert ids.tolist() == [0] * 4
    assert copies.all()
    ids, _ = result(taxa, edges + [(3, 1, 2.)], previous=[0] * 4, phy=True)
    assert ids.tolist() == [0, 1, 1, 1]


def test_do_not_use_isolated_copies_as_ordinary_bridges():
    ids, copies = result([0, 1, 2, 3], [(0, 3, 10.)], previous=[0, 0, 1, 2])
    assert ids.tolist() == list(range(4))
    assert not copies.any()


def test_multicopy_join_requires_support_across_species_or_repeated_votes():
    taxa = [0, 0, 1, 2, 3, 3, 4, 5]
    groups = [0] * 4 + [3] * 4
    edge = [(0, 4, 9.)]
    joined, _ = result(taxa, edge, groups=groups, phy=True)
    assert joined.tolist() == groups
    # Four votes across four of six species give sufficient breadth.
    joined, _ = result(taxa, edge + [(2, 6, 7.)], groups=groups, phy=True)
    assert not joined.any()
    # Only two query taxa but six independent query-by-taxon votes.
    sp = np.asarray(taxa, np.int32)
    g = np.asarray(groups, np.int32)
    votes = np.array([[0, 0, 0, 4, 4, 4], [4, 6, 7, 0, 2, 3]], np.int32)
    for n in (5, 6):
        new = np.zeros_like(g)
        rec._guard_duplicates(g, sp, new, *rec.composition(g, sp)[:2], votes[:, :n])
        assert np.array_equal(new, g) == (n < 6)


def test_multicopy_support_excludes_competing_copies_and_other_parents():
    taxa = np.array([0, 0, 1, 2, 3, 3, 4, 5, 6], np.int32)
    groups = np.array([0] * 4 + [1] * 4 + [2], np.int32)
    h = rec.evidence.leaders(taxa, ([0, 2, 2, 2, 2], [4, 4, 5, 8, 3], [10., 8., 7., 9., 4.]))
    votes = rec._support(groups, h)
    assert votes.tolist() == [[0, 2], [4, 8]]
    new = np.array([0] * 8 + [2], np.int32)
    rec._guard_duplicates(groups, taxa, new, *rec.composition(groups, taxa)[:2], votes)
    assert np.array_equal(groups, new)


def test_multicopy_guard_rolls_back_transitive_parent_only():
    g = np.array([0, 0, 0, 1, 2, 2, 2, 3, 4], np.int32)
    sp = np.array([0, 0, 1, 2, 3, 3, 4, 0, 4], np.int32)
    new = np.array([0] * 7 + [3, 3], np.int32)
    votes = np.array([[0, 4, 7], [3, 3, 8]], np.int32)
    rec._guard_duplicates(g, sp, new, *rec.composition(g, sp)[:2], votes)
    assert new.tolist() == [0, 0, 0, 1, 2, 2, 2, 3, 3]


def test_tied_competitor_does_not_bridge():
    ids, _ = result([0, 1, 1], [(0, 1, 9.), (0, 2, 9.)], phy=True)
    assert ids.tolist() == [0, 1, 2]


def test_length_and_within_species_copy_vetoes():
    for phy in (False, True):
        ids, _ = result([0, 1], [(0, 1, 5.)], lengths=[100, 60], phy=phy)
        assert (ids[0] != ids[1]) == phy
        ids, _ = result([0, 1, 0], [(0, 1, 5.), (0, 2, 6.)], phy=phy)
        assert (ids[0] == ids[1]) == phy


@pytest.mark.parametrize("overlap", [8, 9, 10, 11])
def test_core_split_requires_repeated_taxonomic_evidence(overlap):
    sp = np.array(list(range(11)) + list(range(overlap)) + [0, 0], np.int32)
    groups = np.zeros(len(sp), np.int32)
    edges = [(0, i, 7.) for i in range(1, 11)]
    edges += [(11, 11 + i, 8.) for i in range(1, overlap)]
    # Two residual copies: one with a weaker one-sided hit to the second core
    # and one with no evidence, which stays with the larger core.
    edges += [(len(sp) - 2, 12, 2.)]
    labels = separate_cores(groups, sp, evidence(sp, edges))
    assert len(set(labels)) == (2 if overlap >= 10 else 1)
    assert labels[-1] == labels[0]
    assert labels[-2] == labels[11]
