"""Exercise application modes without research drivers or benchmark data."""

import json
from pathlib import Path
import random
import shutil
import subprocess
import sys

import pytest

from orthohmm.search.msa_center_star import _load_pair_align
from tests.support import fixture


ROOT = Path(__file__).resolve().parents[2]
pytestmark = pytest.mark.integration


def run_fixture(tmp_path, options, proteins=None):
    inputs = tmp_path / "inputs"
    inputs.mkdir()
    if proteins is None:
        proteins = fixture()
    for species, sequences in proteins.items():
        (inputs / (species + ".faa")).write_text(
            "".join(f">{gene}\n{sequence}\n" for gene, sequence in sequences.items())
        )
    before = {path: path.read_bytes() for path in inputs.iterdir()}
    output = tmp_path / "output"
    output.mkdir()
    metrics = tmp_path / "metrics.json"
    command = [sys.executable, "-m", "orthohmm", str(inputs), "-o", str(output),
               "-c", "1", "--threads_per_worker", "1", "--metrics_json", str(metrics)]
    for option, value in options.items():
        command.append("--" + option)
        if value is not True:
            command.append(str(value))
    result = subprocess.run(command, cwd=ROOT, capture_output=True, text=True, timeout=180)
    assert result.returncode == 0, result.stdout + result.stderr
    assigned = []
    singletons = 0
    for line in (output / "orthohmm_orthogroups.txt").read_text().splitlines():
        group, raw = line.split(":", 1)
        members = raw.split()
        assert group and members
        assigned.extend(members)
        singletons += len(members) == 1
    assert sorted(assigned) == sorted(gene for genes in proteins.values() for gene in genes)
    assert before == {path: path.read_bytes() for path in inputs.iterdir()}
    report = json.loads(metrics.read_text())
    assert report["status"] == "complete"
    assert report["counts"]["singletons"] == singletons
    assert f"Number of singletons: {singletons}" in map(str.strip, result.stdout.splitlines())
    for name, value in options.items():
        if name in report["metadata"]:
            expected = str(Path(value).resolve()) if name in {"aligner", "tree_builder"} else value
            assert report["metadata"][name] == expected
    return output, report


@pytest.fixture
def native_alignment():
    try:
        _load_pair_align()
    except RuntimeError:
        pytest.skip("Native pair_align kernel required; run make kernels")


@pytest.mark.parametrize("profile", ["standard", "high_sensitivity"])
def test_sequence_only_cli_does_not_run_tree_tools(tmp_path, native_alignment, profile):
    output, report = run_fixture(tmp_path, dict(accuracy_profile=profile, phylogeny="off",
                                               aligner="missing-mafft-for-sequence-only-test",
                                               tree_builder="missing-fasttree-for-sequence-only-test"))
    assert report["metadata"]["accuracy_profile"] == profile
    assert "phylogeny" not in report["stages"]
    assert "phylogeny_candidates" not in report["stages"]
    assert not (output / "orthohmm_phylogeny").exists()


@pytest.mark.parametrize("options", [
    {},
    {"profile_sequence_weighting": "henikoff"},
    {"profile_projection_policy": "residue_preserving"},
    {"profile_projection_policy": "residue_preserving", "profile_sequence_weighting": "henikoff_cluster"},
    {"profile_alignment_policy": "strict_span_guard"},
    {"search_candidate_policy": "protected_union", "search_result_order": "canonical",
     "search_max_candidates_per_query": 8},
])
def test_high_sensitivity_modes(tmp_path, native_alignment, options):
    _, report = run_fixture(tmp_path, dict(accuracy_profile="high_sensitivity", **options))
    assert report["metadata"]["accuracy_profile"] == "high_sensitivity"


@pytest.mark.parametrize("mode", ["off", "reconcile"])
def test_recovery_cli(tmp_path, native_alignment, mode):
    opts = dict(accuracy_profile="high_sensitivity", search_result_order="canonical",
                family_recovery=True, phylogeny=mode)
    if mode == "reconcile":
        pytest.importorskip("dendropy")
        if not shutil.which("mafft") or not (shutil.which("FastTree") or shutil.which("fasttree")):
            pytest.skip("Phylogeny integration requires MAFFT and FastTree")
        opts.update(phylogeny_candidates="satellite_v2", phylogeny_root_rule="species_overlap",
                    phylogeny_pair_rule="positive_paralogy", species_tree_rooting="min_variance")
    out, report = run_fixture(tmp_path, opts)
    assert "family_recovery" in report["stages"] and "missing_taxon_search" in report["stages"]
    assert report["counts"]["recovery_significant_hits"] <= report["counts"]["recovery_candidates"]
    directory = out / "orthohmm_phylogeny"
    if mode == "off":
        assert not directory.exists()
        assert "recovery_core_splits" in report["counts"]
        return
    manifest = json.loads((directory / "provenance_manifest.json").read_text())
    assert manifest["family_recovery"]["root_choices"]
    assert (directory / "orthohmm_recovery.tsv").read_text().startswith("recovery_family")
    assert manifest["results"]["root_hogs"] == report["counts"]["orthogroups"]


def test_cli_counts_isolated_leiden_members(tmp_path, native_alignment):
    proteins = fixture()
    proteins["S1"]["S1_isolate"] = "".join(
        random.Random(381).choices("ACDEFGHIKLMNPQRSTVWY", k=200)
    )
    _, report = run_fixture(
        tmp_path, {"accuracy_profile": "high_sensitivity", "clustering": "leiden"}, proteins
    )
    assert report["counts"]["singletons"] >= 1


@pytest.mark.parametrize("tree_mode", ["supplied", "infer"])
@pytest.mark.parametrize("explicit_mode", [False, True])
@pytest.mark.parametrize("aligner_name", ["mafft", "famsa"])
def test_phylogeny_cli(tmp_path, native_alignment, tree_mode, explicit_mode, aligner_name):
    pytest.importorskip("dendropy")
    aligner = shutil.which(aligner_name)
    tree_builder = shutil.which("FastTree") or shutil.which("fasttree")
    if not aligner or not tree_builder:
        pytest.skip(f"Phylogeny integration requires {aligner_name} and FastTree")
    tools = tmp_path / "tools"
    tools.mkdir()
    (tools / aligner_name).symlink_to(aligner)
    (tools / "FastTree").symlink_to(tree_builder)
    options = dict(accuracy_profile="high_sensitivity", phylogeny="reconcile",
                   phylogeny_candidates="satellite_v2",
                   phylogeny_root_rule="species_overlap", phylogeny_pair_rule="positive_paralogy",
                   aligner=str(tools / aligner_name), tree_builder=str(tools / "FastTree"))
    if explicit_mode:
        options["species_tree_mode"] = tree_mode
    if tree_mode == "supplied":
        tree = tmp_path / "species.nwk"
        tree.write_text("[&R] ((S1:1,S2:1):1,(S3:1,S4:1):1);\n")
        options["species_tree"] = str(tree)
    elif explicit_mode:
        options["species_tree_rooting"] = "min_variance"
    output, report = run_fixture(tmp_path, options)
    assert report["metadata"]["phylogeny"] == "reconcile"
    assert report["metadata"]["species_tree_mode"] == tree_mode
    directory = output / "orthohmm_phylogeny"
    assert (directory / "species_tree.rooted.nwk").is_file()
    manifest = json.loads((directory / "provenance_manifest.json").read_text())
    assert manifest["species_tree_mode"] == tree_mode
    assert (manifest["species_tree_inference"]["families"] > 0) == (tree_mode == "infer")
    summary = json.loads((output / "orthohmm_phylogeny/reconciliation_summary.json").read_text())
    assert summary["candidate_families"] > 0
    assert summary["reconciled_families"] > 0
