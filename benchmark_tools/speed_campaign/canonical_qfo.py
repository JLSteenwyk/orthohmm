"""Verify the canonical QfO replay starting from archived hits and refined seeds."""
import argparse
from pathlib import Path

import numpy as np

# Import the selected production build before legacy scripts modify sys.path.
from orthohmm import orthohmm as engine
from orthohmm.accuracy import load_accuracy_checkpoint
from profile_cli import prepared_inputs
from replay_qfo import PANEL, check, digest, frozen, write_json
from benchmark_tools.run_canonical_downstream import (
    filename_block_order, load_membership_constraints, prepare_partition, validate_ownership,
)

REPORT = "4094edabe97de658603a9346178f0952a67957346fb73ecd4de6bc463b5fbe48"
PROVENANCE = "bdc912ebb214d5280d7df85c9dc40d0ebb95511a273f294b8393e1eb9f7a6d48"


def verify_order(original, ordered, owners):
    names, species, q, t, scores = original
    if names != ordered[0] or not np.array_equal(species, ordered[1]):
        raise ValueError("Changed registry")
    for a, b in zip(original[1:], ordered[1:], strict=True):
        if a.dtype != b.dtype or a.shape != b.shape:
            raise ValueError("Changed array layout")
    classes = validate_ownership(names, species, owners)["classes"]
    starts, ends, order = filename_block_order(species, q, t, classes)
    offset = 0
    for i in order:
        end = offset + int(ends[i] - starts[i])
        for src, dst in zip((q, t, scores), ordered[2:], strict=True):
            if src[starts[i]:ends[i]].tobytes() != dst[offset:end].tobytes():
                raise ValueError("Changed hit order or values")
        offset = end
    if offset != len(scores) or len(order) != len(classes)**2:
        raise ValueError("Missing species pairs or hits")
    return dict(genes=len(names), species=len(classes), hits=offset, blocks=len(order))


def load_hits(record):
    check(record)
    return load_accuracy_checkpoint(Path(record["path"]).parent, verify=True)


def sources(panel, provenance):
    expected = {r["filename"]: r["sha256"] for r in provenance["input_proteomes"]}
    records = panel["input_fastas"]
    if len(expected) != 78 or len(provenance["input_proteomes"]) != 78 or len(records) != 78 or expected != {
            Path(r["path"]).name: r["sha256"] for r in records}:
        raise ValueError("Different proteomes")
    for record in records:
        check(record)
    return [Path(record["path"]) for record in records]


def stage(paths, expected, out):
    # The original directory contains a staging manifest as well as FASTAs.
    out.mkdir(exist_ok=False)
    for path in paths:
        (out/path.name).symlink_to(path.resolve(strict=True))
    if prepared_inputs(out, len(paths))[1] != expected:
        raise ValueError("Staged proteomes differ")


def owners_for(paths):
    owners = {}
    for path in paths:
        with path.open() as stream:
            for line in stream:
                if line.startswith(">"):
                    gene = line[1:].split()[0]
                    if gene in owners:
                        raise ValueError("Duplicate gene")
                    owners[gene] = path.name
    return owners


def verify_candidates(reference, fresh):
    for key in ("candidate_partition", "membership_constraints"):
        for arm in (reference, fresh):
            check(arm[key])
        if reference[key]["sha256"] != fresh[key]["sha256"]:
            raise ValueError(f"Different {key}")
    a, b = reference["expansion"], fresh["expansion"]
    for key in ("profile", "parameters", "merges", "seed_families", "candidate_families",
                "iterations", "directed_relations", "membership_policy"):
        if a[key] != b[key]:
            raise ValueError(f"Different expansion: {key}")
    for key in ("seed_sidecar", "candidate_checkpoint"):
        if digest(Path(a[key])) != digest(Path(b[key])):
            raise ValueError(f"Different {key}")


def run(root, out, stage_only=False):
    results = root/"benchmarks/results"
    panel = frozen(results/"qfo_corrected_factorial_v1/manifest.json", PANEL)
    archive = results/"canonical_downstream_r1_v1_20261014"
    report = frozen(archive/"results.json", REPORT)
    row, = [r for r in report["arms"] if r["dataset"] == "QfO" and r["label"] == "canonical"]
    native = archive/"QfO/canonical/native/orthohmm_phylogeny"
    provenance = frozen(native/"provenance_manifest.json", PROVENANCE)
    paths = sources(panel, provenance)
    if stage_only:
        expected = {r["filename"]: r["sha256"] for r in provenance["input_proteomes"]}
        stage(paths, expected, out)
        return
    out.mkdir(exist_ok=False)
    candidate = row["candidate"]
    if (candidate["candidate_partition"]["sha256"] != provenance["input_cluster_sha256"]
            or candidate["expansion"]["merges"] != provenance["membership_reconciliation"]["constraints"]):
        raise ValueError("Candidate inputs not bound to native results")
    ordered = load_hits(row["ordering"]["manifest"])
    layout = verify_order(load_hits(panel["numeric_checkpoint"]["manifest"]), ordered,
                          owners_for(paths))
    evidence = dict(report=REPORT, provenance=PROVENANCE, panel=PANEL, layout=layout,
                    engine=str(engine.__file__), engine_sha256=digest(Path(engine.__file__)),
                    checkpoint=row["ordering"]["manifest"], seed=candidate["seed_partition"])
    check(evidence["seed"])
    write_json(out/"order.json", evidence)
    print(layout, flush=True)
    names, species, *hits = ordered
    fresh = prepare_partition(Path(evidence["seed"]["path"]), out/"candidate", names,
                              species, tuple(hits), True, engine._expand_phylogeny_candidates,
                              load_membership_constraints)
    verify_candidates(candidate, fresh)
    write_json(out/"verified.json", dict(**evidence, candidate=fresh))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--stage-only", action="store_true",
                        help="Prepare only the pinned FASTAs for a fresh diagnostic")
    args = parser.parse_args()
    run(args.archive.resolve(), args.out.resolve(), args.stage_only)
