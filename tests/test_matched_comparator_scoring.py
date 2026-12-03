import gzip
from io import StringIO
import json

from Bio import Phylo
import pytest

from benchmark_tools.assess_matched_comparator_qfo import broccoli_pairs, convert, hieranoid_lca_pairs
from benchmark_tools.score_matched_comparator_groups import orthobench, three_kingdoms
from benchmark_tools.score_orthobench_partition import score_partition


def test_orthobench_extension_equals_partition_with_uncertain_and_missing_genes():
    groups = [{"a", "b", "outside"}, {"c", "d", "e", "uncertain"}]
    refs = {"x": {"a", "b", "c", "missing"}, "y": {"d", "e", "uncertain"}}
    uncertain = {"x": {"outside"}, "y": {"uncertain"}}
    extended = orthobench(groups, refs, uncertain)
    prior = score_partition(groups, refs, uncertain)
    assert extended["f1"] == pytest.approx(prior["f_score"] / 100)
    assert extended["precision"] == pytest.approx(prior["precision"] / 100)
    assert extended["recall"] == pytest.approx(prior["recall"] / 100)


def test_overlap_counts_each_direct_pair_once_without_closing_paths():
    groups = [{"a", "b"}, {"a", "b", "c"}, {"c", "d"}]
    refs = {"x": {"a", "b", "c"}, "y": {"d", "e"}}
    weighted = orthobench(groups, refs, {})
    assert (weighted["tp"], weighted["fp"], weighted["fn"]) == (1.5, 1.5, 1)
    marker = three_kingdoms(groups, list(refs.values()))
    assert (marker["tp"], marker["fp"], marker["fn"]) == (3, 1, 1)


def test_qfo_hieranoid_uses_lca_groups_not_root_clique(tmp_path):
    tree = Phylo.read(StringIO("((A,B)Node1,C)Root;"), "newick")
    for node, content in (("Node1", "x:1,2\ny:3\n"), ("Root", "x:1,3,4\ny:2\n")):
        (tmp_path / node).mkdir()
        (tmp_path / node / f"{node}.expandedGroups.txt").write_text(content)
    owners = {"1": ("A", "P1"), "2": ("B", "P2"), "3": ("B", "P3"), "4": ("C", "P4")}
    assert set(hieranoid_lca_pairs(tree, tmp_path, owners)) == {
        ("P1", "P2"), ("P1", "P4"), ("P3", "P4"),
    }


def test_hieranoid_descendant_references_preserve_lca_filter(tmp_path):
    tree = Phylo.read(StringIO("(((A,B)Node1,C)Node2,D)Root;"), "newick")
    rows = {"Node1": "Child:1,2\n", "Node2": "Middle:Child,3\n", "Root": "Top:Middle,4\n"}
    for node, content in rows.items():
        (tmp_path / node).mkdir()
        (tmp_path / node / f"{node}.expandedGroups.txt").write_text(content)
    owners = {str(i): (name, f"P{i}") for i, name in enumerate("ABCD", 1)}
    pairs = list(hieranoid_lca_pairs(tree, tmp_path, owners))
    assert len(pairs) == len(set(pairs)) == 6
    assert ("P1", "P2") in pairs and ("P3", "P4") in pairs

    (tmp_path / "Node2/Node2.expandedGroups.txt").write_text("Middle:Top,3\n")
    with pytest.raises(ValueError, match="descendant group Top"):
        list(hieranoid_lca_pairs(tree, tmp_path, owners))


def test_hieranoid_rejects_unqualified_ambiguous_group(tmp_path):
    tree = Phylo.read(StringIO("((A,B)Node1,(C,D)Node2)Root;"), "newick")
    rows = {"Node1": "Cluster:1,2\n", "Node2": "Cluster:3,4\n", "Root": "Top:Cluster,1\n"}
    for node, content in rows.items():
        (tmp_path / node).mkdir()
        (tmp_path / node / f"{node}.expandedGroups.txt").write_text(content)
    owners = {str(i): (name, f"P{i}") for i, name in enumerate("ABCD", 1)}
    with pytest.raises(ValueError, match="ambiguous descendant group Cluster"):
        list(hieranoid_lca_pairs(tree, tmp_path, owners))


def test_broccoli_pair_reader_checks_normalized_accession_owners(tmp_path):
    pairs = tmp_path / "native.tsv"
    pairs.write_text("tr|P2|name\tsp|P1|name\n")
    assert list(broccoli_pairs(pairs, {"P1": "A", "P2": "B"})) == [("P1", "P2")]
    with pytest.raises(ValueError, match="same-species"):
        list(broccoli_pairs(pairs, {"P1": "A", "P2": "A"}))


def test_native_pair_receipt_records_unique_coverage_and_missing_species(tmp_path):
    native = tmp_path / "native"
    (native / "dir_step4").mkdir(parents=True)
    (native / "dir_step4/orthologous_pairs.txt").write_text("P2\tP1\nP1\tP2\nP3\tP2\n")
    out = tmp_path / "output"
    out.mkdir()
    owners = {"P1": "A", "P2": "B", "P3": "A", "P4": "C"}
    mapping = tmp_path / "mapping.json.gz"
    with gzip.open(mapping, "wt") as stream:
        json.dump({"mapping": dict.fromkeys(owners, 1)}, stream)
    receipt = convert("broccoli", native, out, owners, mapping)
    assert (receipt["raw_pairs"], receipt["unique_pairs"], receipt["duplicate_pairs"]) == (3, 2, 1)
    coverage = receipt["coverage"]
    assert (coverage["input_proteins"], coverage["covered_proteins"]) == (4, 3)
    assert (coverage["input_species"], coverage["covered_species"]) == (3, 2)
    assert coverage["species_pair_counts"] == [{"species": ["A", "B"], "pairs": 2}]
