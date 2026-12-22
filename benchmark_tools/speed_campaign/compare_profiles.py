"""Require matched inputs and exact output parity for two diagnostic runs."""
import argparse
import json
from pathlib import Path

from profile_cli import digest, summarize


def read(path):
    return json.loads(path.read_text())


def outputs(root, phy):
    work = root / "orthohmm_working_res"
    checkpoint = work / "high_sensitivity_checkpoint"
    paths = [root / "orthohmm_orthogroups.txt", work / "orthohmm_edges.txt",
             work / "orthohmm_edges_clustered.txt"]
    paths.extend(checkpoint / f for f in ("gene_names.txt", "gene_to_species.npy",
                                          "hit_queries.npy", "hit_targets.npy", "hit_scores.npy"))
    if phy:
        paths.extend(work / f for f in ("phylogeny_candidate_merges.json",
                                       "phylogeny_candidate_seeds.tsv",
                                       "phylogeny_candidate_superfamilies.txt"))
        trees = root / "orthohmm_phylogeny"
        paths.extend(trees / f for f in ("species_tree.rooted.nwk",
                                         "orthohmm_hierarchical_orthogroups.tsv",
                                         "orthohmm_pairwise_orthologs.tsv",
                                         "orthohmm_pairwise_orthologs_confidence.tsv",
                                         "orthohmm_reconciliation_nodes.tsv",
                                         "orthohmm_root_hogs.tsv"))
        paths.extend(sorted((trees / "gene_trees").glob("*.nwk")))
    return {str(p.relative_to(root)): digest(p) for p in paths}


def inspect(root):
    manifest = read(root / "manifest.json")
    metrics = read(root / "metrics.json")
    if metrics["status"] != "complete":
        raise ValueError(f"incomplete CLI run: {root}")
    inputs = manifest["inputs"]
    if not inputs or any(digest(root / "input" / f) != sha for f, sha in inputs.items()):
        raise ValueError("input drift")
    trace = summarize(root / "trace", len(inputs))
    pairs = trace["comparisons"]
    saved = read(root / "profile.json")
    if saved.get("raw_scores", []) != trace["raw_scores"]:
        raise ValueError("Raw scores do not reproduce the profile")
    if saved["comparisons"] != pairs or saved.get("expansion", []) != trace["expansion"]:
        raise ValueError("trace does not reproduce the profile")
    expected = metrics["counts"].get("high_sensitivity_profile_candidates")
    if "expansion" in saved and expected and (
        len(trace["expansion"]) != 2 or trace["expansion"][0]["count"] != expected
    ):
        raise ValueError("incomplete expansion candidate or self-threshold trace")
    if {r["query"] for r in pairs} != set(inputs):
        raise ValueError("unexpected comparison names")
    for field, key in (("count", "search_candidates"), ("kept", "significant_hits")):
        if sum(r[field] for r in pairs) != metrics["counts"][key]:
            raise ValueError(f"trace does not reproduce {key}")
    phy = "--phylogeny" in manifest["flags"]
    files = outputs(root / "out", phy)
    if phy:
        n = metrics["counts"]["phylogeny_reconciled_families"]
        for suffix in ("raw", "rooted", "reconciled"):
            if sum("/gene_trees/" in f and f.endswith(f".{suffix}.nwk") for f in files) != n:
                raise ValueError(f"missing {suffix} trees")
    return {"inputs": inputs, "pairs": pairs, "files": files, "expansion": trace["expansion"],
            "raw_scores":trace["raw_scores"]}


HITS = tuple("orthohmm_working_res/high_sensitivity_checkpoint/hit_" + field + ".npy"
             for field in ("queries", "targets", "scores"))


def sorted_hit_rows(root):
    import numpy as np
    arrays = [np.load(root / "out" / name, allow_pickle=False) for name in HITS]
    if any(x.ndim != 1 or x.shape != arrays[0].shape for x in arrays):
        raise ValueError("Invalid checkpoint hit shape")
    # Sort whole rows, including multiplicity, not each column separately.
    order = np.lexsort(arrays[::-1])
    return [(x.dtype.str, x[order].tobytes()) for x in arrays]


def leiden_passes(root):
    """Require four high-sensitivity passes, in order in the parent trace."""
    passes = []
    for path in (root / "trace").glob("*.jsonl"):
        with path.open() as stream:
            for row in map(json.loads, stream):
                if row["stage"] == "execute_leiden":
                    passes.append((path, row))
    if len(passes) != 4 or len({path for path, _ in passes}) != 1:
        raise ValueError("Expected four ordered Leiden passes")
    result = []
    for _, row in passes:
        graph = row.get("graph", {})
        if not (graph.get("clusters") and graph.get("names")
                and set(graph.get("columns", {})) == {"sources", "targets", "weights"}):
            raise ValueError("Missing Leiden graph evidence")
        result.append((row["seed"], row["resolution"], row["isolates"], graph))
    return result


def compare(left, right, allow_legacy=False, require_raw=False, *, sort_hits=False, require_leiden=False):
    if left.samefile(right):
        raise ValueError("need distinct output directories")
    a, b = inspect(left), inspect(right)
    if a["inputs"] != b["inputs"]:
        raise ValueError("different inputs")
    if a["pairs"] != b["pairs"]:
        raise ValueError("candidate or significant hit arrays differ")
    raw_checked = bool(a["raw_scores"] and b["raw_scores"])
    if require_raw and not raw_checked:
        raise ValueError("Missing raw Viterbi scores")
    if raw_checked and a["raw_scores"] != b["raw_scores"]:
        raise ValueError("Raw Viterbi scores differ")
    expansion_checked = bool(a["expansion"] and b["expansion"])
    if not expansion_checked and not allow_legacy:
        raise ValueError("missing expansion evidence")
    if expansion_checked and a["expansion"] != b["expansion"]:
        raise ValueError("expansion pairs or scores differ")
    if require_leiden and leiden_passes(left) != leiden_passes(right):
        raise ValueError("Leiden configuration, graph or partition differs")
    mismatched = [f for f in sorted(a["files"].keys() | b["files"].keys())
                  if a["files"].get(f) != b["files"].get(f)]
    reordered = []
    if sort_hits and any(name in mismatched for name in HITS):
        if sorted_hit_rows(left) != sorted_hit_rows(right):
            raise ValueError("Different checkpoint hit rows")
        reordered = [name for name in mismatched if name in HITS]
        mismatched = [name for name in mismatched if name not in HITS]
    if mismatched:
        raise ValueError(f"{len(mismatched)} output differences: {mismatched[:10]}")
    return dict(comparisons=len(a["pairs"]), identical_files=len(a["files"])-len(reordered),
                reordered_files=reordered,
                expansion_checked=expansion_checked, raw_checked=raw_checked,
                candidates=sum(row["count"] for row in a["pairs"]),
                hits=sum(row["kept"] for row in a["pairs"]))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("reference", type=Path)
    parser.add_argument("candidate", type=Path)
    parser.add_argument("--allow-legacy", action="store_true",
                        help="Permit a partial comparison without expansion trace data")
    parser.add_argument("--require-raw", action="store_true", help="Require pre-normalization score digests")
    parser.add_argument("--require-leiden", action="store_true",
                        help="Compare all four high-sensitivity graphs and partitions")
    parser.add_argument("--sort-hits", action="store_true",
                        help="Allow only a joint permutation of the checkpoint hit rows")
    args = parser.parse_args()
    print(json.dumps(compare(args.reference, args.candidate, args.allow_legacy, args.require_raw,
                             sort_hits=args.sort_hits, require_leiden=args.require_leiden), indent=2))
