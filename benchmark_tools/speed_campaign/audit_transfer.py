"""Verify transfer family replays against their fixed input archives."""
import argparse
import json
from pathlib import Path

from audit_family_replay import check_policy, tree_hashes
from canonical_alignment import POLICIES, differences, families, read
from evaluate_replay import (check_result, compare_pairs, gene_species, pair_rows, phy,
                             topology, validate_partition)
from panel_check import family_files, partition_hash
from profile_cli import digest
import replay_qfo
import replay_three
import replay_ygob


def markers(trees, provenance, taxa):
    directory = trees/"species_tree_inference"
    checkpoint = read(directory/"checkpoint.json")
    data = provenance["species_tree_inference"]
    count = provenance["results"]["species_tree_families"]
    family_files(directory, count, False)
    ids = {p.stem for p in (directory/"candidate_fastas").glob("*.faa")}
    selected = data["selected_family_ids"]
    placement = data["placement_family_ids"]
    if (data["families"] != count or len(selected) != count or set(selected) != ids
            or len(set(placement)) != len(placement) or not set(placement) <= ids
            or len(placement) != data["placement_families"]):
        raise ValueError("Incorrect marker inventory")
    for key in ("selected_family_ids", "placement_family_ids", "minimum_core_taxa"):
        if checkpoint[key] != data[key]:
            raise ValueError("Marker checkpoint disagrees on "+key)
    tree = trees/"species_tree.rooted.nwk"
    matrix = directory/"species_tree_alignment.faa"
    if (checkpoint["status"] != "complete" or digest(tree) != checkpoint["species_tree_sha256"]
            or checkpoint["species_tree_sha256"] != provenance["species_tree_sha256"]
            or digest(matrix) != checkpoint["supermatrix_sha256"]):
        raise ValueError("Species tree or supermatrix changed")
    clades = topology(tree)
    if set().union(*clades) != taxa:
        raise ValueError("Wrong species in rooted tree")
    return clades


def inventory(trees, candidates, taxa):
    provenance = read(trees/"provenance_manifest.json")
    summary = read(trees/"reconciliation_summary.json")
    if (provenance["results"] != summary or len(candidates) != summary["candidate_families"]
            or len(candidates) != summary["bypassed_families"] + summary["reconciled_families"]):
        raise ValueError("Inconsistent family counts")
    family_files(trees, summary["reconciled_families"], True)
    clades = markers(trees, provenance, taxa)
    tree_hash = tree_hashes(trees, candidates, provenance["species_tree_sha256"])
    aligned = families(trees)
    return provenance, clades, aligned, dict(trees=tree_hash, count=len(aligned),
                                             alignments=partition_hash(sorted(aligned.items())))


def compare_settings(before, after):
    check_result(after["results"], before["results"])
    for key in ("input_proteomes", "input_cluster_sha256", "mode", "species_tree_mode",
                "species_tree_rooting", "root_duplication_rule", "pair_orthology_rule", "tools"):
        if before[key] != after[key]:
            raise ValueError("Different inference inputs: "+key)
    for key in ("policy", "constraints"):
        if before["membership_reconciliation"][key] != after["membership_reconciliation"][key]:
            raise ValueError("Different reconciliation: "+key)
    for key in ("selected_family_ids", "placement_family_ids", "minimum_core_taxa"):
        if before["species_tree_inference"][key] != after["species_tree_inference"][key]:
            raise ValueError("Changed marker assignment: "+key)


def preflight(archive, panel, qfo_label="transfer_check"):
    if panel == "qfo":
        return replay_qfo.preflight(archive, qfo_label)
    if panel == "three":
        return replay_three.preflight(archive)
    if panel == "ygob":
        return replay_ygob.preflight(archive)
    raise ValueError("Unknown transfer panel")


def check_scores(panel, folder, receipt, reference, *, create=False):
    scorer = {"three": replay_three, "ygob": replay_ygob}[panel]
    scores = scorer.assessment(folder, receipt, *reference)
    if create:
        replay_qfo.write_json(folder/"assessment.json", scores)
    if scores != read(folder/"assessment.json"):
        raise ValueError(f"{panel} score differs from replay")
    return scores


def audit(archive, panel, folder=None, arm=None, pilot=None):
    receipt, old, source, _, *reference = preflight(archive, panel)
    candidate = Path(receipt["candidate"]["path"])
    clusters = {f"Family{i:07d}": genes for i, genes in enumerate(phy._read_clusters(candidate))}
    species = gene_species(source, receipt["files"])
    taxa = set(species.values())
    before, old_clades, old_aligned, control = inventory(old, clusters, taxa)
    result = dict(panel=panel, families=len(clusters), species=len(taxa), archive=control)
    if folder is None:
        control["pairs"] = sum(1 for _ in pair_rows(old, species))
        return result

    replay = read(folder/"replay.json")
    replay_qfo.verify_replay(folder, replay)
    if (read(folder/"inputs.json") != receipt or replay["pipeline"] != digest(Path(phy.__file__))
            or replay["aligner"] != "mafft"):
        raise ValueError("Changed replay source or inputs")
    manifest = read(pilot)
    if (manifest["screen"] != digest(Path(__file__).with_name("alignment_screen.py"))
            or manifest["policies"] != POLICIES
            or any(digest(Path(p)) != sha for p, sha in manifest["tools"].items())
            or any(t["path"] not in manifest["tools"] for t in before["tools"].values())):
        raise ValueError("Screen, tools or policy changed")
    policy = check_policy(folder, arm, manifest)
    trees = folder/"orthohmm_phylogeny"
    after, clades, aligned, evidence = inventory(trees, clusters, taxa)
    compare_settings(before, after)
    partition = validate_partition(candidate, folder/"orthohmm_working_res/orthohmm_edges_clustered.txt")
    if replay["partition"] != partition or replay["summary"] != after["results"]:
        raise ValueError("Inconsistent replay summary or partition")
    result.update(arm=arm, policy=policy, replay=evidence, partition=partition,
                  changed_alignments=differences(old_aligned, aligned),
                  same_species_topology=clades == old_clades,
                  pairs=compare_pairs(old, trees, species))
    if panel in ("three", "ygob"):
        result["busco" if panel == "three" else "ygob"] = check_scores(panel, folder, receipt, reference)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("panel", choices=("qfo", "ygob", "three"))
    parser.add_argument("--folder", type=Path)
    parser.add_argument("--arm", choices=tuple(POLICIES))
    parser.add_argument("--pilot", type=Path)
    args = parser.parse_args()
    if len({x is None for x in (args.folder, args.arm, args.pilot)}) != 1:
        parser.error("Supply folder, arm and pilot together or none for archive validation")
    print(json.dumps(audit(**vars(args)), indent=2, allow_nan=False))
