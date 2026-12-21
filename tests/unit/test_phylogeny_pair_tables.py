"""Pair tables must retain the original bytes and publication behavior."""
import pytest

from orthohmm.phylogeny_pipeline import _write_pair_tables


def tables(directory):
    return tuple((directory / ("orthohmm_pairwise_orthologs" + suffix + ".tsv")).read_text()
                 for suffix in ("", "_confidence"))


def test_pair_tables_stable_order_and_confidence(tmp_path):
    scores = {("b","c"): "low", ("a","b"): "high", ("a","c"): "medium"}
    _write_pair_tables(tmp_path, set(scores), scores, {"a":"A", "b":"B", "c":"C"})
    assert tables(tmp_path) == (
        "gene_a\tspecies_a\tgene_b\tspecies_b\na\tA\tb\tB\na\tA\tc\tC\nb\tB\tc\tC\n",
        "gene_a\tspecies_a\tgene_b\tspecies_b\tconfidence\n"
        "a\tA\tb\tB\thigh\na\tA\tc\tC\tmedium\nb\tB\tc\tC\tlow\n",
    )


def test_pair_tables_empty_and_failed_replacement(tmp_path):
    _write_pair_tables(tmp_path, set(), {}, {})
    empty = tables(tmp_path)
    assert empty == ("gene_a\tspecies_a\tgene_b\tspecies_b\n\n",
                     "gene_a\tspecies_a\tgene_b\tspecies_b\tconfidence\n\n")
    with pytest.raises(KeyError):
        _write_pair_tables(tmp_path, {("a","b"), ("b","c")}, {("a","b"):"high"},
                           {"a":"A","b":"B","c":"C"})
    assert tables(tmp_path) == empty
    assert not list(tmp_path.glob("*.tmp"))
