"""Opt-in integration and independent pair and membership constraints."""
from dataclasses import replace
import json

import numpy as np
import pytest

from orthohmm import family_recovery as rec, phylogeny_pipeline as pp
from orthohmm.accuracy import validate_family_recovery
from orthohmm.args_processing import process_args
from orthohmm.metrics import PipelineMetrics
from orthohmm.parser import create_parser
from orthohmm.recovery_output import PhylogenyRecovery
from orthohmm.recovery_pipeline import recover_families
from orthohmm.search.sequences import SequenceStore


def test_option_requires_canonical_high_sensitivity(tmp_path):
    parser = create_parser()
    assert "family_recovery" not in process_args(parser.parse_args([str(tmp_path)]))
    for flags in ([], ["--accuracy_profile", "high_sensitivity"]):
        with pytest.raises(SystemExit) as exc:
            process_args(parser.parse_args([str(tmp_path), "--family_recovery", *flags]))
        assert exc.value.code == 1
    args = parser.parse_args([str(tmp_path), "--family_recovery", "--accuracy_profile",
                              "high_sensitivity", "--search_result_order", "canonical"])
    assert process_args(args)["family_recovery"]


def test_recovery_phylogeny_policy():
    settings = ("high_sensitivity", "canonical", "default", "builtin", None, "satellite_v2")
    config = pp.PhylogenyConfig(mode="reconcile", species_tree_rooting="min_variance",
                root_duplication_rule="species_overlap", pair_orthology_rule="positive_paralogy")
    validate_family_recovery(*settings, config)
    for kwargs in ({"root_duplication_rule": "supported_children"}, {"species_tree_mode": "supplied"},
                   {"pair_orthology_rule": "lca"}, {"satellite_membership_rule": "high_confidence_path"}):
        with pytest.raises(ValueError, match="satellite_v2"):
            validate_family_recovery(*settings, replace(config, **kwargs))


def test_sequence_recovery_real_search(tmp_path):
    rng = np.random.default_rng(77)
    protein = "".join(rng.choice(list("ACDEFGHIKLMNPQRSTVWY"), 230))
    names = list("abc")
    for name in names:
        (tmp_path / name).write_text(f">{name}\n{protein}\n")
    store = SequenceStore.from_fasta_directory(tmp_path, names[::-1])
    cluster_path = tmp_path / "groups"
    sp = np.arange(3, dtype=np.int32)
    groups = np.array([0, 0, 1], np.int32)
    for threads in (1, 2):
        cluster_path.write_text("a b\nc\n")
        with PipelineMetrics(None) as metrics:
            recover_families(
                previous=groups, sequence=groups, cluster_path=cluster_path, hits=([], [], []),
                gene_names=names, gene_ids={g: i for i, g in enumerate(names)}, sp=sp,
                lengths=[len(protein)] * 3, store=store, matrix="BLOSUM62", threshold=1e-4,
                threads=threads, phylogenetic=False, metrics=metrics,
            )
        assert cluster_path.read_text() == "a b c\n"


def test_no_closure_inside_source_family(tmp_path):
    names = ["a1", "a2", "b", "c", "d"]
    sp = np.array([0, 0, 1, 2, 3], np.int32)
    genes = dict(zip(names, list("AABCD")))
    g = np.array([0, 0, 0, 1, 2], np.int32)
    h = rec.evidence.leaders(sp, ([0, 3], [3, 0], [4., 4.]))
    plan = rec.RecoveryPlan.prepare(sp, g, g, np.full(len(g), 100), h, phylogenetic=True)
    recovery = PhylogenyRecovery(plan, dict(zip(names, range(len(sp)))))
    source = pp.FamilyOutcome("F0", tuple(names[:3]), (tuple(names[:3]),), (("a1", "b"),),
                              (("a1", "b", "high"),), None, False)
    outcomes = [source, pp._bypass_family("F1", ("c",), genes), pp._bypass_family("F2", ("d",), genes)]
    result = pp._write_stage_outputs(outcomes, tmp_path / "clusters", tmp_path, genes, {}, recovery)
    assert result.root_hogs == 2 and result.ortholog_pairs == 4
    assert (tmp_path / "clusters").read_text() == "a1 a2 b c\nd\n"
    rows = (tmp_path / "orthohmm_pairwise_orthologs_confidence.tsv").read_text().splitlines()
    pairs = [line.split("\t") for line in rows[1:]]
    assert {(r[0], r[2], r[-1]) for r in pairs} == {
        ("a1", "b", "high"), ("a1", "c", "medium"), ("a2", "c", "medium"), ("b", "c", "medium"),
    }
    provenance = json.loads((tmp_path / "provenance_manifest.json").read_text())
    assert provenance["family_recovery"]["cross_family_pairs"] == 3
    hierarchy = (tmp_path / "orthohmm_hierarchical_orthogroups.tsv").read_text()
    assert "F0.root\tRecovery0000000.root" in hierarchy
    assert "F1.root\tRecovery0000000.root" in hierarchy
    assert "F2.root\t\t" in hierarchy
    assert "hmm_complement" in hierarchy
    assert (tmp_path / "orthohmm_recovery.tsv").read_text().count("\n") == 3


def test_local_constraints_cannot_span_candidates():
    rows = [{"source_genes": ["b"], "target_genes": ["a"]}]
    assert pp._local_constraints([("F", ("a", "b"))], rows) == {"F": rows}
    with pytest.raises(pp.PhylogenyConfigurationError, match="crosses"):
        pp._local_constraints([("F", ("a",)), ("G", ("b",))], rows)
    out = pp._bypass_family("F", ("a", "b"), {"a": "A", "b": "A"})
    parts = pp._root_partition(out, rows, "high_confidence_pair")
    assert parts == {frozenset("a"), frozenset("b")}


@pytest.mark.parametrize("rooted", [True, False])
def test_midpoint_requires_intact_membership_and_never_overrides_explicit_root(tmp_path, rooted):
    pytest.importorskip("dendropy")
    path = tmp_path / "species.tree"
    path.write_text("[&R] ((A,B),C);\n")
    tree = pp.parse_species_tree(str(path), ["A.faa", "B.faa", "C.faa"]).tree
    config = pp.PhylogenyConfig(mode="reconcile", root_duplication_rule="species_overlap",
                                pair_orthology_rule="positive_paralogy")
    raw = ("[&R] " if rooted else "") + "((g00000000:1,g00000001:1):1,g00000002:2);"
    args = (raw, "F", ("a", "b", "c"), tree, {"a": "A", "b": "B", "c": "C"}, config, False, False)
    ref, original = pp._choose_reconciliation(*args)
    new, outcome = pp._choose_reconciliation(*args, recovery_constraints=())
    assert outcome.root_choice == ("reference" if rooted else "midpoint")
    assert outcome.root_groups == original.root_groups
    assert outcome.ortholog_pairs == original.ortholog_pairs
    if rooted:
        assert new == ref
