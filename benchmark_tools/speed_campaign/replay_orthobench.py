"""Screen the entire phylogenetic stage on archived OrthoBench candidates."""
import argparse
import json
from pathlib import Path
import shutil
import time

from profile_cli import digest, inputs, pin_cores
from alignment_screen import ALTERNATIVES, FAST_MAFFT, RETREE_TWO, POLICY, screen
from orthohmm import phylogeny_pipeline as phy
from orthohmm.phylogeny import PhylogenyConfig
from benchmark_tools.run_membership_hillclimb import score_orthobench, validate_partition


MERGES = "c9eb544b595f8426b747fa699cfc848e7c02e6dd11518dbc22957dcf19b47c5c"
PRODUCTS = ("species_tree.rooted.nwk", "orthohmm_pairwise_orthologs.tsv",
            "orthohmm_root_hogs.tsv", "orthohmm_reconciliation_nodes.tsv")


def check_source(archive):
    source, expected = inputs(archive, 12)
    original = (archive / "benchmarks/results/threadripper_scaling_v1/run_24"
                / "orthohmm_satellite_v2")
    manifest = json.loads((original/"orthohmm_phylogeny/provenance_manifest.json").read_text())
    records = manifest["input_proteomes"]
    if len(records) != 12 or {p["filename"]: p["sha256"] for p in records} != expected:
        raise ValueError("Different proteomes")
    files = [p["filename"] for p in records]
    candidates = original / "orthohmm_working_res/phylogeny_candidate_superfamilies.txt"
    trace = candidates.with_name("phylogeny_candidate_merges.json")
    if digest(candidates) != manifest["input_cluster_sha256"] or digest(trace) != MERGES:
        raise ValueError("Changed candidate or membership input")
    constraints = json.loads(trace.read_text())
    if len(constraints) != manifest["membership_reconciliation"]["constraints"]:
        raise ValueError("Incomplete membership data")
    return source, original, files, candidates, constraints


def check_result(result, reference):
    if result["checkpoint_hits"] or result.get("remapped_checkpoint_hits") or result["species_tree_checkpoint_hit"]:
        raise ValueError("Unexpected restart")
    for key in ("candidate_families", "reconciled_families", "species_tree_families"):
        if not result[key] or result[key] != reference[key]:
            raise ValueError(f"Different panel: {key}")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("archive", type=Path)
    p.add_argument("out", type=Path)
    p.add_argument("--aligner", required=True)
    policy = p.add_mutually_exclusive_group()
    policy.add_argument("--adaptive", action="store_true")
    policy.add_argument("--fast-mafft", action="store_true")
    policy.add_argument("--retree-two", action="store_true")
    policy.add_argument("--alternative", nargs=2, metavar=("NAME", "EXECUTABLE"))
    args = p.parse_args()
    if args.alternative and args.alternative[0] not in ALTERNATIVES:
        p.error("Alternative must be kalign or clustalo")
    cpus = pin_cores(32)
    source, original, files, candidates, constraints = check_source(args.archive)
    config = PhylogenyConfig(mode="reconcile", species_tree_mode="infer",
                             species_tree_rooting="min_variance",
                             root_duplication_rule="species_overlap",
                             pair_orthology_rule="positive_paralogy",
                             satellite_membership_rule="high_confidence_pair",
                             aligner=args.aligner)
    args.out.mkdir()
    work = args.out / "orthohmm_working_res"
    work.mkdir()
    prediction = work / "orthohmm_edges_clustered.txt"
    shutil.copyfile(candidates, prediction)
    receipt = dict(cpus=cpus, candidates=digest(prediction), merges=MERGES,
                   pipeline=digest(Path(phy.__file__)), aligner=args.aligner)
    if args.adaptive:
        receipt["policy"] = POLICY
    if args.fast_mafft:
        receipt["policy"] = FAST_MAFFT
    if args.retree_two:
        receipt["policy"] = RETREE_TWO
    if args.alternative:
        receipt["policy"] = ALTERNATIVES[args.alternative[0]]
    (args.out/"inputs.json").write_text(json.dumps(receipt, indent=2))
    start = time.monotonic()
    with screen(args.adaptive, args.out, args.aligner, fast_mafft=args.fast_mafft,
                retree_two=args.retree_two, alternative=args.alternative):
        phy.run_phylogeny_stage(str(source), str(args.out), files, config,
                                cpu=len(cpus), membership_constraints=constraints)
    receipt["stage_wall"] = time.monotonic() - start
    before, after = (root / "orthohmm_phylogeny" for root in (original, args.out))
    summaries = [json.loads((d/"reconciliation_summary.json").read_text())
                 for d in (after, before)]
    check_result(*summaries)
    receipt["same_as_archive"] = {k: digest(before/k) == digest(after/k) for k in PRODUCTS}
    receipt["partition"] = validate_partition(candidates, prediction)
    receipt["score"] = score_orthobench(args.archive, prediction)
    (args.out/"replay.json").write_text(json.dumps(receipt, indent=2))
    print(receipt["same_as_archive"], receipt["score"]["official"], receipt["stage_wall"])


if __name__ == "__main__":
    main()
