"""Pair tables must retain the original bytes and publication behavior."""
import pytest

from orthohmm.phylogeny_pipeline import FamilyOutcome, _ordered_pair_rows, _write_pair_tables


def family(*rows):
    return FamilyOutcome("f", (), (), tuple(row[:2] for row in rows), rows, None, False)


def tables(directory):
    return tuple((directory / ("orthohmm_pairwise_orthologs" + suffix + ".tsv")).read_text()
                 for suffix in ("", "_confidence"))


def test_pair_tables_stable_order_and_confidence(tmp_path):
    outcomes = [family(("b", "c", "low")), family(("a", "b", "high"), ("a", "c", "medium"))]
    _write_pair_tables(tmp_path, _ordered_pair_rows(outcomes), {"a":"A", "b":"B", "c":"C"})
    assert tables(tmp_path) == (
        "gene_a\tspecies_a\tgene_b\tspecies_b\na\tA\tb\tB\na\tA\tc\tC\nb\tB\tc\tC\n",
        "gene_a\tspecies_a\tgene_b\tspecies_b\tconfidence\n"
        "a\tA\tb\tB\thigh\na\tA\tc\tC\tmedium\nb\tB\tc\tC\tlow\n",
    )


def test_duplicate_pair_preserves_last_confidence():
    first = family(("a", "b", "low"), ("b", "c", "low"))
    second = family(("a", "b", "high"))
    assert _ordered_pair_rows([first, second]) == [("a", "b", "high"), ("b", "c", "low")]
    assert _ordered_pair_rows([second, first]) == list(first.ortholog_pair_confidence)


@pytest.mark.parametrize("confidence", [(), (("a", "c", "high"),)])
def test_inconsistent_pair_records_rejected(confidence):
    bad = FamilyOutcome("f", (), (), (("a", "b"),), confidence, None, False)
    with pytest.raises(ValueError):
        _ordered_pair_rows([bad])


def test_pair_tables_empty_and_failed_replacement(tmp_path):
    _write_pair_tables(tmp_path, _ordered_pair_rows([family()]), {})
    empty = tables(tmp_path)
    assert empty == ("gene_a\tspecies_a\tgene_b\tspecies_b\n\n",
                     "gene_a\tspecies_a\tgene_b\tspecies_b\tconfidence\n\n")
    with pytest.raises(KeyError):
        _write_pair_tables(tmp_path, [("a","b","high"), ("b","c","low")], {"a":"A","b":"B"})
    assert tables(tmp_path) == empty
    assert not list(tmp_path.glob("*.tmp"))
