"""Tests for baseline recovery, independent of the retained benchmark files."""
import json
from pathlib import Path

import pytest

from panel_check import partition_hash
from panel_stability import seed_partition


def test_recover_seeds_with_two_rounds_and_repeated_anchor(tmp_path: Path):
    (tmp_path/"phylogeny_candidate_superfamilies.txt").write_text("a b c d e\nf\n")
    (tmp_path/"phylogeny_candidate_seeds.tsv").write_text(
        "candidate_family\tseed_families\nFamily0000000\t"
        "Seed0000000,Seed0000001,Seed0000002,Seed0000003\nFamily0000001\tSeed0000004\n")
    trace = tmp_path/"phylogeny_candidate_merges.json"
    merges = [dict(source_genes=[s], target_genes=list(target), source_seed_families=1,
                   target_seed_families=n) for s, target, n in
              [("c", "ab", 1), ("d", "ab", 1), ("e", "abcd", 3)]]
    trace.write_text(json.dumps(merges))
    assert seed_partition(tmp_path, "abcdef", 5) == partition_hash(
        [("a", "b"), ("c",), ("d",), ("e",), ("f",)])
    trace.write_text(json.dumps(merges[1:]))
    with pytest.raises(ValueError, match="memberships"):
        seed_partition(tmp_path, "abcdef", 5)


def test_overlap_and_incomplete_seed_mapping_rejected(tmp_path):
    (tmp_path/"phylogeny_candidate_superfamilies.txt").write_text("a\nb\n")
    (tmp_path/"phylogeny_candidate_seeds.tsv").write_text(
        "candidate_family\tseed_families\nFamily0000000\tSeed0000000\nFamily0000001\tSeed0000000\n")
    with pytest.raises(ValueError, match="seed mapping"):
        seed_partition(tmp_path, "ab", 2)
