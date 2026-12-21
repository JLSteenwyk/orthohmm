"""Supporting transfer check on fixed YGOB candidate families. No tuning."""
import argparse
import json
from pathlib import Path

# Bind the selected build before legacy scorers prepend their repository to sys.path.
from evaluate_replay import gene_species
from replay_qfo import check, digest, frozen, infer, pin_cores, verify_replay, write_json
from benchmark_tools.assemble_ygob_validation import enumerated_counts
from benchmark_tools.score_ygob_groups import membership, read_predictions, score_groups


INPUTS = "d0e7378df8c6669ba7fd8caf335825b475d42c7c2aef12a640ae133660baaf42"
PROVENANCE = "784b64956cf7664a7233d5411cc8b521eb22cf45d61c5a5c3f12c041eb16e7f1"
MERGES = "794a20b7ce39274b80544e23c5c2323f31f27a22e7f513b56349de89e2fb9511"
GROUPS = "b472dd22220f1a53991fd0eda91a70d689aeb0faaf009b62b0444c7e96779e26"
ADMISSION = "d2a8aa5d2901c15e50a162aae8c53c54df261753d5a4c3999e89e641477f7054"
SCORES = "3927d81b1fd851eef3c8ce1343679558ef4f93bcfe2e643435e369587a44a4ef"
HOGS = "orthohmm_root_hogs.tsv"


def assess(groups, pillars, universe):
    if set(membership(groups)) != universe:
        raise ValueError("Incomplete or changed inference universe")
    result = score_groups(groups, pillars, universe)
    if result["counts"] != enumerated_counts(groups, pillars):
        raise ValueError("Pair enumeration mismatch")
    del result["records"]
    return result


def preflight(root):
    results = root/"benchmark_tools/results"
    admission = frozen(results/"ygob_overlap_admission_20260916.json", ADMISSION)
    scores = frozen(results/"ygob_frozen_results_20260916.json", SCORES)
    prepared = root/"benchmarks/work/ygob_validation_v1"
    manifest = frozen(prepared/"manifest.json", INPUTS)
    source = prepared/"input"
    previous = root/"benchmarks/results/ygob_validation_v1/satellite_v2"
    original = previous/"orthohmm_phylogeny"
    provenance = frozen(original/"provenance_manifest.json", PROVENANCE)
    files = [r["filename"] for r in provenance["input_proteomes"]]
    expected = {str(source/r["filename"]):r["sha256"] for r in provenance["input_proteomes"]}
    if (len(expected) != 16 or len(files) != 16 or
            expected != {r["path"]:r["sha256"] for r in manifest["inputs"]}):
        raise ValueError("Unexpected YGOB panel")
    for record in [*manifest["inputs"], manifest["reference"]]:
        check(record)
    candidate = previous/"orthohmm_working_res/phylogeny_candidate_superfamilies.txt"
    constraints = frozen(candidate.with_name("phylogeny_candidate_merges.json"), MERGES)
    if (len(constraints) != provenance["membership_reconciliation"]["constraints"] or
            digest(candidate) != provenance["input_cluster_sha256"] or digest(original/HOGS) != GROUPS):
        raise ValueError("Changed YGOB input partition or predictions")
    universe = set(gene_species(source, files))
    if len(universe) != manifest["proteins"]:
        raise ValueError("Unexpected protein count")
    pillars = json.loads(Path(manifest["reference"]["path"]).read_text())
    before = assess(read_predictions(original/HOGS, "root_hogs"), pillars, universe)
    if before != scores["scores"]["orthohmm_satellite_v2"]:
        raise ValueError("Cannot reproduce YGOB reference score")
    receipt = dict(files=files, inputs=INPUTS, provenance=PROVENANCE, merges=MERGES,
                   candidate=dict(path=str(candidate), sha256=provenance["input_cluster_sha256"]),
                   interpretation=admission["permitted_interpretation"], before=before)
    return receipt, original, source, constraints, pillars, universe


def assessment(folder, receipt, pillars, universe):
    groups = read_predictions(folder/"orthohmm_phylogeny"/HOGS, "root_hogs")
    after = assess(groups, pillars, universe)
    delta = {k:v-receipt["before"]["metrics"][k] for k,v in after["metrics"].items()}
    return dict(after=after, delta=delta)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("archive", type=Path)
    p.add_argument("out", type=Path)
    operation = p.add_mutually_exclusive_group(required=True)
    operation.add_argument("--preflight", action="store_true")
    operation.add_argument("--reference", action="store_true")
    operation.add_argument("--fast-mafft", action="store_true")
    operation.add_argument("--retree-two", action="store_true")
    operation.add_argument("--kalign", type=Path)
    args = p.parse_args()
    cpus = pin_cores(1 if args.preflight else 32)
    out = args.out.resolve()
    out.mkdir()
    receipt, original, source, constraints, pillars, universe = preflight(args.archive.resolve())
    write_json(out/"inputs.json", receipt)
    print(receipt["before"], receipt["interpretation"])
    if args.preflight:
        return
    replay = infer(receipt, original, source, constraints, "mafft", out, cpus,
                   fast_mafft=args.fast_mafft, retree_two=args.retree_two,
                   alternative=("kalign", str(args.kalign.resolve(strict=True))) if args.kalign else None)
    write_json(out/"replay.json", replay)
    verify_replay(out, replay)
    result = assessment(out, receipt, pillars, universe)
    write_json(out/"assessment.json", result)
    print(result)


if __name__ == "__main__":
    main()
