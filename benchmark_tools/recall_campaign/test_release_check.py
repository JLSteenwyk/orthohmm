"""Fail closed on scientific changes; allow different processing times."""
import pytest

from release_check import compare, roster


def test_scoring_roster():
    table = roster()
    assert len(table) == 8
    assert {x["mode"] for x in table.values()} == {"seq", "phy"}
    assert len({x["search"] for x in table.values()}) == 4


def test_wall_time_can_change_but_derived_outputs_cannot():
    old = dict(partition="A", output="B", pairs="C", events="D", tree="E",
               scientific_files="F", recovery_sha256="G", stages_wall_s={"search":5.0})
    new = dict(old, stages_wall_s={"search":6.0})
    actual = dict(genes=5, orthogroups=4, singletons=3)
    ref = dict(old, recovery="G", genes="5", orthogroups="4", singletons="3")
    compare(new, old, ref, actual)
    for k in old:
        corrupted = dict(new, **{k:"x"})
        with pytest.raises(ValueError):
            compare(corrupted, old, ref, actual)
    with pytest.raises(ValueError):
        compare({**new, "extra": None}, old, ref, actual)
    with pytest.raises(ValueError):
        compare(new, old, dict(ref, pairs="X"), actual)
    with pytest.raises(ValueError):
        compare(new, old, ref, dict(actual, singletons=0))


def test_seq_no_phylogeny_products():
    s = dict(partition="A", output="B", stages_wall_s={})
    actual = dict(genes=2, orthogroups=1, singletons=0)
    ref = dict(actual, output="B", partition="A", events="NA", pairs="NA", tree="NA", recovery="NA")
    compare(s, s, ref, actual)
    with pytest.raises(ValueError):
        compare(s, s, dict(ref, recovery="unknown"), actual)
