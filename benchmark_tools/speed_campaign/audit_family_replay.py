"""Read back the complete OrthoBench alignment screen before transfer."""
import argparse
from pathlib import Path
import json

from audit_policies import command_log
from canonical_alignment import POLICIES, differences, families, read
from evaluate_replay import evaluate, check_source, phy
from panel_check import family_files, partition_hash
from profile_cli import digest


def tree_hashes(trees, candidates, species_tree):
    ids = {p.stem for p in (trees/"candidate_fastas").glob("*.faa")}
    files = {p.stem: p for p in (trees/"checkpoints").glob("*.json")}
    if not ids or files.keys() != ids:
        raise ValueError("Missing or extra checkpoints")
    hashes = {}
    for name, path in files.items():
        data = read(path)
        if (data["family_id"] != name or data["status"] != "complete" or
                data["species_tree_sha256"] != species_tree or
                data["genes"] != list(candidates[name])):
            raise ValueError("Checkpoint identity mismatch: "+name)
        for suffix, key in (("raw", "raw"), ("rooted", "rooted"), ("reconciled", "annotated")):
            tree = trees/"gene_trees"/f"{name}.{suffix}.nwk"
            hashes[tree.name] = digest(tree)
            if hashes[tree.name] != data[key+"_tree_sha256"]:
                raise ValueError("Tree changed: "+tree.name)
    return partition_hash(sorted(hashes.items()))


def check_policy(folder, arm, manifest):
    policy = folder/"policy.json"
    log = folder/"commands.jsonl"
    if arm == "exact":
        if log.exists() or policy.exists():
            raise ValueError("Control has policy overrides")
        return dict(fallbacks=0)
    if read(policy)["policy"] != POLICIES[arm]:
        raise ValueError("Unexpected policy")
    return dict(fallbacks=command_log(folder, arm, manifest),
                commands=digest(log), policy=digest(policy))


def audit(archive, folder, arm, pilot):
    _, original, _, candidate, constraints = check_source(archive)
    trees = folder/"orthohmm_phylogeny"
    old = original/"orthohmm_phylogeny"
    before, after = [read(t/"provenance_manifest.json") for t in (old, trees)]
    for key in ("input_proteomes", "input_cluster_sha256", "mode", "species_tree_mode",
                "species_tree_rooting", "root_duplication_rule", "pair_orthology_rule", "tools"):
        if before[key] != after[key]:
            raise ValueError("Different setting: "+key)
    membership = after["membership_reconciliation"]
    if membership["policy"] != "high_confidence_pair" or membership["constraints"] != len(constraints):
        raise ValueError("Different membership policy")
    receipt = read(folder/"inputs.json")
    replay = read(folder/"replay.json")
    if (not receipt.items() <= replay.items() or receipt.get("policy") != POLICIES.get(arm)
            or receipt["pipeline"] != digest(Path(phy.__file__)) or receipt["aligner"] != "mafft"):
        raise ValueError("Wrong pipeline or replay identity")
    manifest = read(pilot)
    if (manifest["screen"] != digest(Path(__file__).with_name("alignment_screen.py"))
            or manifest["policies"] != POLICIES or any(digest(Path(p)) != sha
            for p, sha in manifest["tools"].items())
            or any(t["path"] not in manifest["tools"] for t in after["tools"].values())):
        raise ValueError("Screen source or tools differ from pilot")
    evidence = check_policy(folder, arm, manifest)
    summary = read(trees/"reconciliation_summary.json")
    if (after["results"] != summary or digest(trees/"species_tree.rooted.nwk") != after["species_tree_sha256"]):
        raise ValueError("Summary or species tree mismatch")
    family_files(trees, summary["reconciled_families"], True)
    markers = trees/"species_tree_inference"
    family_files(markers, summary["species_tree_families"], False)
    selected = before["species_tree_inference"]["selected_family_ids"]
    if (selected != after["species_tree_inference"]["selected_family_ids"]
            or set(selected) != {p.stem for p in (markers/"candidate_fastas").glob("*.faa")}):
        raise ValueError("Changed species-tree markers")
    clusters = {f"Family{i:07d}": genes for i, genes in enumerate(phy._read_clusters(candidate))}
    evidence["trees"] = tree_hashes(trees, clusters, after["species_tree_sha256"])
    inputs = families(trees)
    changed = differences(families(old), inputs)
    evidence["alignments"] = partition_hash(sorted(inputs.items()))
    if arm == "exact" and any(changed.values()):
        raise ValueError("Control alignment differs")
    return dict(arm=arm, evidence=evidence, changed_alignments=changed,
                alignment_count=len(inputs), **evaluate(archive, folder))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("folder", type=Path)
    parser.add_argument("arm", choices=("exact", *POLICIES))
    parser.add_argument("pilot", type=Path)
    print(json.dumps(audit(**vars(parser.parse_args())), indent=2, allow_nan=False))
