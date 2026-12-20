import pytest

from orthohmm.parser import create_parser


@pytest.fixture
def parser():
    return create_parser()


class TestParser(object):
    def test_required_only(self, parser):
        fasta_directory = "./tests/samples/"
        parsed = parser.parse_args([fasta_directory])
        assert parsed.fasta_directory == fasta_directory
        assert parsed.clustering == "leiden"
        assert parsed.accuracy_profile == "standard"
        assert parsed.cpm_resolution == "0.1"
        assert parsed.threads_per_worker == 8
        assert parsed.phylogeny == "off"
        assert parsed.species_tree_mode is None
        assert parsed.species_tree is None
        assert parsed.aligner == "mafft"
        assert parsed.tree_builder == "FastTree"
        assert parsed.phylogeny_root_rule == "supported_children"
        assert parsed.phylogeny_pair_rule == "lca"
        assert parsed.phylogeny_candidates == "seed"
        assert parsed.species_tree_rooting == "midpoint"

    @pytest.mark.parametrize("profile", ["standard", "high_sensitivity"])
    def test_sequence_profiles_do_not_enable_phylogeny(self, parser, profile):
        parsed = parser.parse_args(["proteomes", "--accuracy_profile", profile])
        assert parsed.accuracy_profile == profile
        assert parsed.phylogeny == "off"
        assert parsed.species_tree is None

    def test_help_explains_sequence_only_and_phylogenetic_choices(self, parser):
        help_text = parser.format_help()
        assert "--accuracy_profile <standard, high_sensitivity>" in help_text
        assert "Both profiles" in help_text
        assert "remain sequence-only unless --phylogeny reconcile is selected" in help_text
        assert "MAFFT, FastTree, and a species tree are not required" in help_text
        assert "reconcile infers a species tree from single-copy families" in help_text
