"""Compare full canonical diagnostic runs, not end-to-end timing replicates."""
import argparse
import json
from pathlib import Path

from alignment_pilot import validate as check_alignment
from audit_policies import commands
from compare_profiles import inspect, read
from evaluate_replay import (assessment, compare_pairs, gene_species, phy,
                             score_orthobench, topology)
from panel_check import canonical, partition_hash, read_groups, validate
from profile_cli import digest, inputs
from simulation_policies import POLICIES, UPSTREAM, evidence


def matched_search(left, right):
    for field in ("inputs", "pairs", "raw_scores", "expansion"):
        if not left[field] or left[field] != right[field]:
            raise ValueError(f"Missing or different {field}")
    for name in (*UPSTREAM, *("high_sensitivity_checkpoint/"+x for x in
            ("hit_queries.npy", "hit_targets.npy", "hit_scores.npy",
             "gene_names.txt", "gene_to_species.npy"))):
        key = "orthohmm_working_res/"+name
        if left["files"][key] != right["files"][key]:
            raise ValueError(f"Different upstream file: {key}")


def check_trial(run, manifest, arm):
    trial = manifest["trial"]
    if trial["name"] != arm or trial["screen"] != digest(Path(__file__).with_name("alignment_screen.py")):
        raise ValueError("Mislabeled trial or changed screen")
    expected = {"FastTree", "mafft"} | ({"kalign"} if arm == "kalign" else set())
    tools = trial["tools"]
    if (len(tools) != len(expected) or {Path(p).name for p in tools} != expected
            or any(digest(Path(p)) != sha for p, sha in tools.items())):
        raise ValueError("Different tools")
    flags = manifest["flags"]
    for key, value in (("--search_result_order", "canonical"), ("--phylogeny", "reconcile"),
                       ("--species_tree_mode", "infer"), ("--aligner", "mafft"),
                       ("--tree_builder", "FastTree"), ("--phylogeny_candidates", "satellite_v2")):
        if flags.count(key) != 1 or flags[flags.index(key)+1] != value:
            raise ValueError("Unexpected options: "+key)
    if arm == "exact":
        if any((run/"out"/p).exists() for p in ("policy.json", "commands.jsonl")):
            raise ValueError("Control used a policy override")
        return 0
    evidence(run, arm)
    return commands(run, arm, trial)


def alignment_hash(path):
    # Ignore wrapping, case and row order, but retain the exact gap columns.
    return partition_hash(sorted((key, seq.upper()) for key, seq in phy._read_fasta(path).items()))


def families(trees):
    result = {}
    for folder in (trees, trees/"species_tree_inference"):
        for path in (folder/"candidate_fastas").glob("*.faa"):
            aligned = folder/"alignments"/path.name
            check_alignment(phy._read_fasta(path), aligned)
            result[str(path.relative_to(trees))] = (digest(path), alignment_hash(aligned))
    return result


def differences(before, after):
    if not before or before.keys() != after.keys():
        raise ValueError("Different alignment inventory")
    for name in before:
        if before[name][0] != after[name][0]:
            raise ValueError("Different alignment input: "+name)
    return {role: sum(before[k][1] != after[k][1] for k in before
                      if k.startswith(prefix)) for role, prefix in
            (("genes", "candidate_fastas/"), ("markers", "species_tree_inference/"))}


def evaluate(archive, reference, candidate, arm):
    if reference.samefile(candidate) or arm not in POLICIES:
        raise ValueError("Expected distinct reference and alternative")
    runs = (reference.resolve(), candidate.resolve())
    manifests = [read(run/"manifest.json") for run in runs]
    for key in ("code", "inputs", "python"):
        if not manifests[0][key] or manifests[0][key] != manifests[1][key]:
            raise ValueError("Inconsistent "+key)
    flags = [[f.replace(str(run), "ROOT") for f in m["flags"]]
             for run, m in zip(runs, manifests)]
    if flags[0] != flags[1]:
        raise ValueError("Inconsistent CLI flags")
    size = len(manifests[0]["inputs"])
    source, hashes = inputs(archive, size)
    if manifests[0]["inputs"] != hashes:
        raise ValueError("Incorrect benchmark")
    fallbacks = [check_trial(r, m, a) for r,m,a in zip(runs, manifests, ("exact", arm))]
    if not manifests[0]["trial"]["tools"].items() <= manifests[1]["trial"]["tools"].items():
        raise ValueError("Different MAFFT or tree builder")
    traces = [inspect(r) for r in runs]
    matched_search(*traces)
    checks = [validate(r, "new-phy") for r in runs]
    trees = [r/"out/orthohmm_phylogeny" for r in runs]
    work = [r/"out/orthohmm_working_res" for r in runs]
    species = gene_species(source, list(hashes))
    predictions = [w/"orthohmm_edges_clustered.txt" for w in work]
    groups = []
    for tree, w, prediction, check in zip(trees, work, predictions, checks):
        provenance = read(tree/"provenance_manifest.json")
        if (provenance["input_cluster_sha256"] != digest(w/UPSTREAM[0]) or
                {p["filename"]:p["sha256"] for p in provenance["input_proteomes"]} != hashes):
            raise ValueError("Phylogeny input drift")
        partition = canonical(read_groups(prediction, False), species)
        if partition_hash(partition) != check["partition"]:
            raise ValueError("Final and scored partitions differ")
        groups.append(set(partition))
    clades = [topology(t/"species_tree.rooted.nwk") for t in trees]
    taxa = set(species.values())
    if any(set().union(*c) != taxa for c in clades):
        raise ValueError("Different tree participants")
    result = dict(arm=arm, size=size, candidates=sum(x["count"] for x in traces[0]["pairs"]),
                  hits=sum(x["kept"] for x in traces[0]["pairs"]), checks=checks,
                  changed_alignments=differences(*(families(t) for t in trees)),
                  fallback_count=fallbacks[1], same_species_topology=clades[0]==clades[1],
                  groups_lost=len(groups[0]-groups[1]), groups_added=len(groups[1]-groups[0]),
                  pairs=compare_pairs(*trees, species))
    if size == 12:
        scores = [score_orthobench(archive, p) for p in predictions]
        if scores[0]["references"] != scores[1]["references"] or scores[0]["details"]["refogs"] != 70:
            raise ValueError("OrthoBench reference mismatch")
        result["orthobench"] = assessment(*(s["details"] for s in scores))
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("archive", "reference", "candidate"):
        parser.add_argument(key, type=Path)
    parser.add_argument("arm", choices=POLICIES)
    print(json.dumps(evaluate(**vars(parser.parse_args())), allow_nan=False, indent=2))
