import numpy as np
import pytest

import pair_origins as p

NAMES = dict(enumerate("abcdefg"))
IDS = {v: k for k, v in NAMES.items()}
OWNERS = dict(zip("abcdefg", "ABCABEE"))


def node(name, parent, key, genes, event, confidence="-", overlap=0, conflict=False):
    return dict(node_id=name, parent_node_id=parent, species_tree_node=key,
                genes=",".join(genes), source_family="Family0000000", pair_event=event,
                event=event, event_confidence=confidence, species_overlap_count=overlap,
                mapping_conflict=str(conflict).lower())


def sample():
    # a,b form a speciation; their parent maps to the same species node as
    # its ancestor with c. Adding a second copy from A blocks all pairs to d.
    return [
        node("a", "x", "A", "a", "leaf"),
        node("b", "x", "B", "b", "leaf"),
        node("x", "y", "S1", "ab", "speciation", "high"),
        node("c", "y", "C", "c", "leaf"),
        node("y", "z", "S1", "abc", "uncertain", "medium", conflict=True),
        node("d", "z", "A", "d", "leaf"),
        node("z", "", "S1", "abcd", "duplication", overlap=1, conflict=True),
    ]


def group(use_rule=True, nodes=None):
    final = np.array([0, 0, 1, 2, 0, 0, 3])
    src = [[0, 1, 2, 3], [4, 5], [6]]
    return p.reconstruct(src, sample() if nodes is None else nodes, IDS, OWNERS, final, use_rule)


def test_overlap_mapping_and_final_membership():
    family, bypass, within, stats = group(False)
    assert np.array_equal(family, [0, 0, 0, 0, 1, 1, 2])
    assert bypass.tolist() == [False, True, True]
    assert np.array_equal(within, [1*6+1, 2*6+2, 9*6+2, 33*6+5])
    assert stats == dict(families=3, trees=1, single_copy=1, one_species=1, within=4, removed=0)
    _, _, constrained, counts = group()
    assert np.array_equal(constrained, [1*6+1, 33*6+5])
    assert counts["removed"] == 2


@pytest.mark.parametrize("i,k,v", [
    (0, "node_id", "c"), (0, "parent_node_id", "h"), (1, "species_tree_node", "A"),
    (2, "event_confidence", "medium"), (3, "genes", "a"), (4, "pair_event", "speciation"),
    (4, "mapping_conflict", "false"), (4, "genes", "a,b,b"), (6, "species_overlap_count", 0),
    (6, "source_family", "Family0000001"), (6, "parent_node_id", "other")
])
def test_changed_node(i, k, v):
    data = sample()
    data[i][k] = v
    with pytest.raises(ValueError):
        group(nodes=data)


def test_missing_or_extra_gene():
    for src in ([[0,1,2,3], [4,5]], [[0,1,2,3], [4,5], [5]], [[0,1,2,3,4], [5,6]]):
        with pytest.raises(ValueError):
            p.reconstruct(src, sample(), IDS, OWNERS, np.zeros(7), True)
    with pytest.raises(ValueError):
        p.reconstruct([[0,1], [2,3], [4,5], [6]], [], IDS, OWNERS, np.arange(7), True)


def test_high_and_medium_are_not_provenance():
    family, bypass, within, _ = group(False)
    keys = np.array([1, 2, 4, 9, 33])
    final = np.zeros(7, int)

    def classify(codes):
        return p.classify(keys, np.array(codes), family, bypass, within, final)

    cat = classify([1, 2, 3, 2, 1])
    assert cat.tolist() == [1, 2, 3, 2, 5]
    for i, v in enumerate([2, 3, 2, 1, 2]):
        codes = [1, 2, 3, 2, 1]
        codes[i] = v
        with pytest.raises(ValueError):
            classify(codes)
    final[4] = 1
    with pytest.raises(ValueError):
        classify([1, 2, 3, 2, 1])


def test_cross_source_enumeration(tmp_path):
    src = tmp_path / "sources.tsv"
    schema = "recovery_family\tsource_family\tgenes\n"
    sources = "X\tFamily0000001\te,f\nX\tFamily0000002\tg\n"
    fam = np.array([0, 0, 0, 0, 1, 1, 2])
    for body, total, labels in [(sources, 2, np.arange(7)), (sources, 1, np.zeros(7)),
                                (sources*2, 2, np.zeros(7)), (sources.replace("e,f", "e"), 1, np.zeros(7))]:
        src.write_text(schema + body)
        with pytest.raises(ValueError):
            p.verify_joins(src, IDS, fam, labels, total)
    src.write_text(schema + sources)
    p.verify_joins(src, IDS, fam, np.zeros(7), 2)


def test_transitions_include_unlabelled_and_absent():
    base = dict(candidates="ABC", families=2, trees=1, one_species=0, single_copy=1, search="qr")
    left = np.array([1, 3, 5]), np.array([5, 1, 1]), base
    right = np.array([1, 5, 6]), np.array([5, 2, 4]), base
    keys, code = p.contrasts([left, right])
    assert keys.tolist() == [1, 3, 5, 6]
    tp = np.array([1, 0, 1, 0], bool)
    fp = np.array([0, 1, 0, 0], bool)
    values = {(r["before"], r["after"]): (r["tp"], r["fp"], r["unlabelled"])
              for r in p.transitions(code, tp, fp)}
    assert values == {("none","hmm_island"): (0,0,1), ("speciation","none"): (0,1,0),
                      ("single_copy","single_copy"): (1,0,0), ("speciation","conflict"): (1,0,0)}
    with pytest.raises(ValueError):
        list(p.transitions(code, tp, tp))
    for categories in ([1,2,4], [5,4,1]):
        with pytest.raises(ValueError):
            p.contrasts([left, (right[0], np.array(categories), base)])
