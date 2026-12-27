import copy

import pytest

import simulate_check as check
import synthetic_pairs as pairs
from regenerated_readback import check_spectrum


def test_recorded_simulation_links():
    import portable_audit

    portable_audit.simulations()


def lengths(folder):
    p = folder / "family_lengths" / "5.json"
    p.parent.mkdir(parents=True)
    p.write_text("[20, 40]")
    return dict(family_length_assignment=dict(absolute_path=str(p), path=p.name,
                bytes=p.stat().st_size, sha256=check.digest(p)), ortholog_pairs=[["a", "b"], ["b", "c"]])


def test_only_verified_location_is_portable(tmp_path):
    x, y = tmp_path / "a", tmp_path / "b"
    first, second = lengths(x), lengths(y)
    unchanged = copy.deepcopy(first)
    h = check.portable_truth(x, 5, first)
    assert h == check.portable_truth(y, 5, second)
    assert unchanged == first
    second["ortholog_pairs"].reverse()
    assert h != check.portable_truth(y, 5, second)
    with pytest.raises(ValueError, match="assignment"):
        check.portable_truth(x, 5, second)
    (x / "family_lengths/5.json").write_text("[20, 41]")
    with pytest.raises(ValueError, match="Changed"):
        check.portable_truth(x, 5, first)


def test_preserves_entire_derived_truth():
    truth = {"extant_genes": 2, "ortholog_pairs": [["a", "b"]]}
    assert check.portable_truth(None, 5, truth) == check.canonical(truth)


def test_only_evaluated_roster():
    for phase, (_, size) in check.PHASES.items():
        rows = check.rows("R714_cases", phase)
        expected = check.rows("confirmation_design", phase)
        assert len(rows) == size and len(expected) == size
        for r, e in zip(rows, expected):
            assert all(r[key] == e[key] for key in set(e) - {"run", "truth"})
            assert check.recipe.selected(phase, dict(r, seed=int(r["seed"])))
    assert set(check.PHASES) == {"final", "additional_large"}


def test_projection_excludes_within_species_and_allows_native_subset(tmp_path):
    groups = tmp_path / "orthohmm_orthogroups.txt"
    groups.write_text("A: u v w\nB: z\n")
    owners = dict(u="x", v="y", w="x", z="z")
    _, seq, _ = pairs.infer(tmp_path, owners, "original", "seq")
    assert seq == {("u", "v"), ("v", "w")}
    path = tmp_path / "orthohmm_phylogeny/orthohmm_pairwise_orthologs.tsv"
    path.parent.mkdir()
    path.write_text("gene_a\tspecies_a\tgene_b\tspecies_b\nv\ty\tu\tx\n")
    partition, phy, _ = pairs.infer(tmp_path, owners, "recovery", "phy")
    assert phy == {("u", "v")}
    result = pairs.score(phy, partition, (owners, seq, [[], ["u", "v"], ["w", "z"]]))
    assert (result["tp"], result["fp"], result["fn"], result["coverage"]) == (1, 0, 1, .5)
    assert result["merged"] == result["fragmented"] == 1
    path.write_text(path.read_text()+"u\tx\tv\ty\n")
    with pytest.raises(ValueError, match="Invalid native"):
        pairs.oh_native(path, owners)
    groups.write_text("A: u v w\nB: v\n")
    with pytest.raises(ValueError, match="Incomplete"):
        pairs.partition(groups, owners)


def test_of_bidirectional_uses_cartesian_rows(tmp_path):
    for t, s, left, right in [("A", "B", "q, s", "t"), ("B", "A", "t", "q, s")]:
        path = tmp_path / ("Orthologues_" + t) / f"{t}__v__{s}.tsv"
        path.parent.mkdir()
        path.write_text(f"Orthogroup\t{t}\t{s}\nG1\t{left}\t{right}\n")
    owners = dict(q="A", s="A", t="B")
    assert pairs.of_native(tmp_path, owners) == {("q", "t"), ("s", "t")}
    path.write_text(path.read_text().replace("q, s", "q"))
    with pytest.raises(ValueError, match="Asymmetric"):
        pairs.of_native(tmp_path, owners)


def test_explicit_and_implicit_zero_spectrum_counts():
    raw = check.rows("R653_overlap")[0]
    observed = {k: int(v) for k, v in raw.items() if k.startswith(("true_", "false_")) and int(v)}
    assert len(observed) < 15
    check_spectrum(observed, raw)
    with pytest.raises(ValueError, match="spectrum"):
        check_spectrum(dict(observed, false_000=1), raw)
    with pytest.raises(ValueError, match="spectrum"):
        check_spectrum({}, raw)


def test_changed_fasta(tmp_path):
    p = tmp_path / "input/a.fasta"
    p.parent.mkdir()
    p.write_text(">a\nST\n")
    record = dict(bytes=p.stat().st_size, sha256=check.digest(p), path="input/a.fasta")
    check.check(p, record)
    p.write_text(">a\nTS\n")
    with pytest.raises(ValueError, match="Changed"):
        check.check(p, record)
