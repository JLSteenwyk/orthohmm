from argparse import Namespace
import pytest
from pathlib import Path

from orthohmm.args_processing import process_args
from orthohmm.parser import create_parser
from orthohmm.helpers import (
    StartStep,
    StopStep,
    SubstitutionMatrix,
)


here = Path(__file__)


@pytest.mark.parametrize("profile", ["standard", "high_sensitivity"])
def test_sequence_only_arguments_need_no_external_executables(tmp_path, monkeypatch, profile):
    monkeypatch.setattr("orthohmm.args_processing.find_executable", lambda command: None)
    monkeypatch.setattr("orthohmm.args_processing.shutil.which", lambda command: None)
    parsed = create_parser().parse_args([str(tmp_path), "--accuracy_profile", profile,
                                        "--phylogeny", "off", "-c", "1"])
    result = process_args(parsed)
    assert result["accuracy_profile"] == profile
    assert result["phylogeny"] == "off"
    assert result["species_tree"] is None
    assert result["search_mode"] == "builtin"
    assert result["clustering"] == "leiden"


@pytest.fixture
def args():
    kwargs = dict(
        fasta_directory=f"{here.parent.parent}/samples/",
        output_directory=f"{here.parent.parent}/samples/",
        phmmer="phmmer",
        cpu=8,
        single_copy_threshold=0.5,
        mcl="mcl",
        inflation_value=1.5,
        start=None,
        stop=None,
        substitution_matrix=SubstitutionMatrix.blosum62,
        evalue=0.0001,
        search_mode="builtin",
        clustering="mcl",
        cpm_resolution=0.1,
    )
    return Namespace(**kwargs)


class TestArgsProcessing(object):
    def test_process_args_input_directory_dne(self, args):
        args.fasta_directory = "some/file/that/doesnt/exist"
        with pytest.raises(SystemExit):
            process_args(args)

    def test_process_args_output_directory_dne(self, args):
        args.output_directory = "some/file/that/doesnt/exist"
        with pytest.raises(SystemExit):
            process_args(args)

    def test_process_args_phmmer_not_installed(self, args):
        # phmmer-missing only fails when the user explicitly opts into the
        # legacy phmmer search path; in builtin mode (the default) phmmer
        # is optional and process_args falls through.
        args.phmmer = "phmmer-that-dne"
        args.search_mode = "phmmer"
        with pytest.raises(SystemExit):
            process_args(args)

    def test_process_args_mcl_not_installed(self, args):
        # Missing mcl should fail only when the user opts into MCL
        # clustering.
        args.mcl = "mcl-that-dne"
        args.clustering = "mcl"
        with pytest.raises(SystemExit):
            process_args(args)

    def test_process_args_default_clustering_does_not_require_mcl(self, args):
        args.clustering = None
        args.mcl = "mcl-that-dne"
        res = process_args(args)
        assert res["clustering"] == "leiden"
        assert res["mcl"] == "mcl-that-dne"

    def test_process_args_default_single_copy_threshold(self, args):
        args.single_copy_threshold = None
        res = process_args(args)
        assert res["single_copy_threshold"] == 0.5

    def test_process_args_default_inflation_value(self, args):
        args.inflation_value = None
        res = process_args(args)
        assert res["inflation_value"] == 1.5

    def test_process_args_refinement_profile(self, args):
        args.refinement_profile = "qfo"
        res = process_args(args)
        assert res["refinement_profile"] == "qfo"

    def test_process_args_accuracy_profile(self, args):
        args.accuracy_profile = "high_sensitivity"
        args.clustering = "leiden"
        res = process_args(args)
        assert res["accuracy_profile"] == "high_sensitivity"

    def test_high_sensitivity_rejects_phmmer(self, args):
        args.accuracy_profile = "high_sensitivity"
        args.search_mode = "phmmer"
        args.phmmer = "true"
        args.clustering = "leiden"
        with pytest.raises(SystemExit):
            process_args(args)

    def test_high_sensitivity_rejects_mcl(self, args):
        args.accuracy_profile = "high_sensitivity"
        args.clustering = "mcl"
        args.mcl = "true"
        with pytest.raises(SystemExit):
            process_args(args)

    def test_process_args_default_evalue_threshold(self, args):
        args.evalue = None
        res = process_args(args)
        assert res["evalue_threshold"] == 0.0001

    def test_process_args_default_start(self, args):
        args.start = None
        res = process_args(args)
        assert res["start"] is None

    def test_process_args_search_res_start(self, args):
        args.start = "search_res"
        res = process_args(args)
        assert res["start"] is StartStep.search_res

    def test_process_args_substitution_matrix_default(self, args):
        args.substitution_matrix = "BLOSUM62"
        res = process_args(args)
        assert res["substitution_matrix"] is SubstitutionMatrix.blosum62

    def test_process_args_default_stop(self, args):
        args.stop = None
        res = process_args(args)
        assert res["stop"] is None

    def test_process_args_prepare_stop(self, args):
        args.stop = "prepare"
        res = process_args(args)
        assert res["stop"] == StopStep.prepare

    def test_process_args_infer_stop(self, args):
        args.stop = "infer"
        res = process_args(args)
        assert res["stop"] == StopStep.infer

    def test_process_args_write_stop(self, args):
        args.stop = "write"
        res = process_args(args)
        assert res["stop"] == StopStep.write

    def test_process_args_expected_keywords(self, args):
        res = process_args(args)
        expected_keys = [
            "fasta_directory",
            "output_directory",
            "phmmer",
            "cpu",
            "single_copy_threshold",
            "mcl",
            "inflation_value",
            "start",
            "stop",
            "substitution_matrix",
            "evalue_threshold",
            "search_mode",
            "clustering",
            "cpm_resolution",
            "refinement_profile",
            "accuracy_profile",
            "metrics_json",
            "threads_per_worker",
            "phylogeny",
            "species_tree_mode",
            "species_tree",
            "aligner",
            "tree_builder",
            "phylogeny_root_rule",
            "phylogeny_pair_rule",
            "phylogeny_candidates",
            "species_tree_rooting",
            "satellite_membership_rule",
            "gene_tree_support_mode",
        ]
        assert sorted(res.keys()) == sorted(expected_keys)

    def test_process_args_phylogeny_defaults_off(self, args):
        res = process_args(args)
        assert res["phylogeny"] == "off"
        assert res["species_tree_mode"] == "supplied"
        assert res["species_tree"] is None
        assert res["phylogeny_root_rule"] == "supported_children"
        assert res["phylogeny_pair_rule"] == "lca"
        assert res["phylogeny_candidates"] == "seed"
        assert res["species_tree_rooting"] == "midpoint"
        assert res["gene_tree_support_mode"] == "legacy"

    @pytest.mark.parametrize("profile", ["satellite_v1", "satellite_v2"])
    def test_satellite_phylogeny_candidates_require_high_sensitivity(
        self, args, profile
    ):
        args.phylogeny_candidates = profile

        with pytest.raises(SystemExit):
            process_args(args)

    @pytest.mark.parametrize("tree, expected", [(None, "infer"), ("known.nwk", "supplied")])
    def test_reconcile_selects_tree_source(self, tmp_path, monkeypatch, tree, expected):
        monkeypatch.setattr("orthohmm.phylogeny.resolve_executable", lambda cmd, role: cmd)
        parsed_trees = []
        monkeypatch.setattr("orthohmm.phylogeny.parse_species_tree",
                            lambda path, files: parsed_trees.append(path))
        argv = [str(tmp_path), "--phylogeny", "reconcile"]
        if tree is not None:
            argv.extend(["--species_tree", tree])
        result = process_args(create_parser().parse_args(argv))
        assert result["species_tree_mode"] == expected
        assert parsed_trees == ([tree] if tree else [])

    def test_reconcile_supplied_requires_species_tree(self, args):
        args.phylogeny = "reconcile"
        args.species_tree_mode = "supplied"
        args.species_tree = None
        with pytest.raises(SystemExit):
            process_args(args)

    def test_retree2_requires_mafft_and_reconciliation(self, tmp_path, monkeypatch):
        monkeypatch.setattr("orthohmm.phylogeny.resolve_executable", lambda cmd, role: cmd)
        argv = [str(tmp_path), "--mafft_gene_strategy", "retree2"]
        with pytest.raises(SystemExit) as err:
            process_args(create_parser().parse_args(argv))
        assert err.value.code == 1
        argv.extend(["--phylogeny", "reconcile"])
        assert process_args(create_parser().parse_args(argv))["mafft_gene_strategy"] == "retree2"
        with pytest.raises(SystemExit) as err:
            process_args(create_parser().parse_args(argv + ["--aligner", "famsa"]))
        assert err.value.code == 1
