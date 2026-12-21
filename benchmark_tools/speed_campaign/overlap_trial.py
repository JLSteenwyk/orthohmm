"""Paired phylogenetic overlap pilot on the small bacterial candidates."""
import argparse
import json
import os
from pathlib import Path
import resource
import shutil
import subprocess
import sys
from time import monotonic

from compare_profiles import read
from profile_cli import digest, pin_cores
from replay_orthobench import check_result, phy, PhylogenyConfig

MERGES = "e0599f0a35026103389ba2ecab154d4bb0b9c47bc9d3d214a4d53073839c4446"
CLUSTERS = "4ca208f8cc0a985047b7675e136150af2d67a843e3744ae4a9c6a007909d376e"


def run(source, output, aligner, threads):
    ref = source/"out/orthohmm_phylogeny"
    manifest = read(ref/"provenance_manifest.json")
    files = [item["filename"] for item in manifest["input_proteomes"]]
    for item in manifest["input_proteomes"]:
        if digest(source/"input"/item["filename"]) != item["sha256"]:
            raise ValueError("Changed source")
    work = source/"out/orthohmm_working_res"
    merges = work/"phylogeny_candidate_merges.json"
    candidate = work/"phylogeny_candidate_superfamilies.txt"
    if digest(merges) != MERGES or digest(candidate) != CLUSTERS:
        raise ValueError("Unexpected candidates")
    output.mkdir()
    predictions = output/"orthohmm_working_res/orthohmm_edges_clustered.txt"
    predictions.parent.mkdir()
    shutil.copyfile(candidate, predictions)
    config = PhylogenyConfig(mode="reconcile", species_tree_mode="infer",
                             species_tree_rooting="min_variance", root_duplication_rule="species_overlap",
                             pair_orthology_rule="positive_paralogy", satellite_membership_rule="high_confidence_pair",
                             aligner=aligner)
    start = monotonic()
    phy.run_phylogeny_stage(str(source/"input"), str(output), files, config,
                            cpu=threads, membership_constraints=read(merges))
    wall = monotonic()-start
    tree = output/"orthohmm_phylogeny"
    summary = read(tree/"reconciliation_summary.json")
    check_result(summary, manifest["results"])
    end_species = (tree/"species_tree_inference/species_tree.raw.nwk").stat().st_mtime
    early = sum(p.stat().st_mtime < end_species for p in (tree/"gene_trees").glob("*.raw.nwk"))
    files = [p for p in tree.rglob("*") if p.suffix in (".nwk", ".tsv", ".faa")]
    if len(list((tree/"gene_trees").glob("*.nwk"))) != 3*summary["reconciled_families"]:
        raise ValueError("Incomplete gene trees")
    print(json.dumps(dict(wall=wall, early=early, rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        source=digest(Path(phy.__file__)), partition=digest(predictions),
        files={str(p.relative_to(tree)): digest(p) for p in files})))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for key in ("source", "baseline", "candidate", "output"):
        p.add_argument(key, type=Path)
    p.add_argument("--aligner", required=True)
    p.add_argument("--threads", type=int, default=4)
    p.add_argument("--pairs", type=int, default=3)
    p.add_argument("--candidate-first", action="store_true")
    p.add_argument("--worker", action="store_true")
    args = p.parse_args()
    cpus = pin_cores(args.threads)
    if args.worker:
        run(args.source, args.output, args.aligner, len(cpus))
        return
    args.output.mkdir()
    ref = None
    with (args.output/"trial.jsonl").open("x") as data:
        for rep in range(args.pairs):
            direction = -1 if (rep + int(args.candidate_first)) % 2 else 1
            for arm in ("baseline", "candidate")[::direction]:
                folder = args.output/f"{arm}-{rep}"
                cmd = [sys.executable, __file__, args.source, args.baseline, args.candidate,
                       folder, "--worker", "--aligner", args.aligner, "--threads", str(len(cpus))]
                env = dict(os.environ, PYTHONPATH=f"{getattr(args, arm).resolve()}:{Path(__file__).resolve().parents[2]}")
                result = json.loads(subprocess.check_output(cmd, env=env, text=True))
                identity = (result.pop("files"), result["partition"])
                if ref is None:
                    ref = identity
                if ref != identity:
                    raise ValueError("Different outputs")
                result.update(replicate=rep, arm=arm, cpus=cpus, files=len(ref[0]))
                print(json.dumps(result), file=data, flush=True)
                print(arm, rep, result["wall"], result["early"], result["files"], flush=True)


if __name__ == "__main__":
    main()
