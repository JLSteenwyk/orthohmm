"""Score native groups without discarding overlapping memberships."""

import argparse
from collections import Counter, defaultdict
import csv
from itertools import combinations
import json
from math import comb, isclose
from pathlib import Path

from benchmark_tools.normalize_three_kingdoms_orthogroups import (
    iter_fastoma, iter_orthomcl, iter_root_hogs,
)
from benchmark_tools.orthobench_stage_diagnostics import read_clusters
from benchmark_tools.prepare_ob_candidate_neighborhood import check, record
from benchmark_tools.run_installed_orthobench import fasta_ids
from benchmark_tools.score_orthobench_partition import read_named_groups
from three_kingdoms.score_against_busco import read_ogs


def metrics(tp, fp, fn):
    precision = tp / (tp + fp) if tp + fp else 0.0
    recall = tp / (tp + fn) if tp + fn else 0.0
    return dict(f1=2 * precision * recall / (precision + recall) if precision + recall else 0.0,
                precision=precision, recall=recall, tp=tp, fp=fp, fn=fn)


def orthobench(groups, references, uncertain):
    """Extend the partition score by counting distinct co-membership pairs per RefOG."""
    ref_members = set().union(*references.values())
    memberships = defaultdict(list)
    for group in groups:
        for gene in group & ref_members:
            memberships[gene].append(group)
    tp = fp = fn = 0.0
    for name, original in references.items():
        excluded = uncertain.get(name, set())
        reference = original - excluded
        n = len(reference)
        if n < 2:
            raise ValueError(f"RefOG {name} has fewer than two eligible proteins")
        doubles = false = 0
        for gene in reference:
            neighbors = set().union(*memberships.get(gene, ())) - excluded - {gene}
            doubles += len(neighbors & reference)
            false += len(neighbors - reference)
        true = doubles // 2
        tp += true / (n - 1)
        fp += false / (n - 1)
        fn += (comb(n, 2) - true) / (n - 1)
    return metrics(tp, fp, fn)


def three_kingdoms(groups, refs):
    universe = set().union(*refs)
    if sum(map(len, refs)) != len(universe):
        raise ValueError("BUSCO reference is not a partition")
    expected = {pair for ref in refs for pair in combinations(sorted(ref), 2)}
    predicted = {pair for group in groups for pair in combinations(sorted(group & universe), 2)}
    return metrics(len(expected & predicted), len(predicted - expected), len(expected - predicted))


def native_groups(path):
    groups = []
    labels = set()
    for line in path.read_text().splitlines():
        if not line:
            continue
        label, delimiter, members = line.partition(":")
        genes = members.split()
        if not label or not delimiter or label in labels or not genes or len(set(genes)) != len(genes):
            raise ValueError(f"Invalid group row in {path}: {label!r}")
        labels.add(label)
        groups.append(set(genes))
    if not groups:
        raise ValueError(f"No groups in {path}")
    return groups


def run(repo, dataset, staged_fastas, predictions, frozen_precision_table):
    results = repo / "benchmark_tools/results"
    register = results / "all_benchmark_metadata_integrated_20261004_v3/register.json"
    sources = [record(p) for p in (register, frozen_precision_table, predictions, Path(__file__))]
    records = json.loads(register.read_text())["rows"]
    rows = [row for row in records if row["dataset"] == dataset]
    expected_metrics = dict(zip(
        ("orthohmm_high_sensitivity", "orthohmm_phylogeny_satellite_v2",
         "orthofinder_3_1_5_full", "orthofinder_3_1_5_sequence_only",
         "sonicparanoid_2_0_9", "proteinortho_6_3_6", "fastoma_0_3_5", "orthomcl_1_4"),
        ("OrthoHMM2-Seq", "OrthoHMM2-Phy", "OrthoFinder-Phy", "OrthoFinder-Seq",
         "SonicParanoid", "ProteinOrtho", "FastOMA", "OrthoMCL"),
    ))
    if sorted(r["key"] for r in rows) != sorted(expected_metrics):
        raise ValueError("Baseline panel identity changed")
    table = {}
    with frozen_precision_table.open(newline="") as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            table[(row["Benchmark"], row["Configuration"])] = {
                key.lower(): value for key, value in row.items()
            }
    if dataset == "OrthoBench":
        ref = results / "orthobench_paired_uncertainty_20260916.json"
        sources.append(record(ref))
        receipts = json.loads(ref.read_text())["inputs"]
        sources.extend(receipts["references"] + receipts["uncertain"])
        refdir = Path(receipts["references"][0]["path"]).parent
        refs = read_named_groups(refdir, [Path(r["path"]).name for r in receipts["references"]])
        uncertain = read_named_groups(refdir / "low_certainty_assignments",
                                      [Path(r["path"]).name for r in receipts["uncertain"]])
        inventory = results / "installed_ob_input_inventory_20260926.json"
        sources.append(record(inventory))
        matched_inputs = json.loads(inventory.read_text())["inputs"]
        scorer = lambda groups: orthobench(groups, refs, uncertain)
        metric_key, benchmark = "weighted_refog_F1", "OrthoBench"
    else:
        ref = repo / "three_kingdoms/busco/reference_orthogroups.txt"
        sources.append(record(ref))
        refs = read_ogs(ref)
        matched_inputs = next(row["input_records"] for row in rows
                              if row["key"] == "orthofinder_3_1_5_full")
        scorer = lambda groups: three_kingdoms(groups, refs)
        metric_key, benchmark = "BUSCO_reference_pair_F1", "Three Kingdoms (supplementary)"
    formats = {"fastoma_0_3_5": iter_fastoma, "orthomcl_1_4": iter_orthomcl,
               "orthohmm_phylogeny_satellite_v2": iter_root_hogs} if dataset == "OrthoBench" else {}
    baseline = {}
    for row in rows:
        key = row["key"]
        path = Path(row["output_records"][0]["path"])
        sources.append(row["output_records"][0])
        if key in formats:
            groups = [set(genes) for _, genes in formats[key](path)]
        elif dataset == "ThreeKingdoms":
            groups = read_ogs(path)
        else:
            groups = read_clusters(path)
        current = scorer(groups)
        prior = table[(benchmark, expected_metrics[key])]
        if not isclose(current["f1"], row["scores"][metric_key], abs_tol=1e-10, rel_tol=0):
            raise ValueError(f"Baseline F1 changed: {key}: {current['f1']}")
        for field in ("f1", "precision", "recall"):
            if not isclose(current[field], float(prior[field]), abs_tol=1e-9, rel_tol=0):
                raise ValueError(f"Baseline {field} changed: {key}: {current[field]}")
        baseline[key] = current

    files = sorted(p for p in staged_fastas.iterdir() if p.suffix in {".fa", ".fasta"})
    actual = [record(p) for p in files]
    def identities(items):
        return {Path(r["path"]).name: (r["bytes"], r["sha256"]) for r in items
                if Path(r["path"]).suffix in {".fa", ".fasta"}}
    if len(files) != 12 or identities(actual) != identities(matched_inputs):
        raise ValueError("Expected precisely the twelve frozen FASTA inputs")
    sources.extend(actual)
    universe = fasta_ids(files)
    groups = native_groups(predictions)
    members = Counter(g for group in groups for g in group)
    foreign = set(members) - universe
    if foreign:
        raise ValueError(f"{len(foreign)} foreign IDs, e.g. {sorted(foreign)[:5]}")
    overlaps = sorted(g for g, n in members.items() if n > 1)
    for item in sources:
        check(item)
    return dict(dataset=dataset, scores=scorer(groups), baseline_parity=baseline, sources=sources,
                input_proteins=len(universe), grouped_proteins=len(members), groups=len(groups),
                overlapping_members=overlaps, semantics="unique non-transitive co-membership pairs")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dataset", choices=("OrthoBench", "ThreeKingdoms"))
    parser.add_argument("input", type=Path)
    parser.add_argument("predictions", type=Path)
    parser.add_argument("frozen_precision_table", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    result = run(Path(__file__).resolve().parents[1], args.dataset, args.input, args.predictions,
                 args.frozen_precision_table)
    with args.output.open("x") as stream:
        json.dump(result, stream, indent=2, sort_keys=True)
        stream.write("\n")
    print(result["scores"])
