"""Offline assessment for fresh canonical runs. Never score a cached candidate replay."""
import argparse
import json
import os
from pathlib import Path

from audit_canonical_qfo import TREE, fresh, gene_species, qfo_inputs
from audit_protected import evaluate
from canonical_alignment import digest, read
from profile_cli import pin_cores
from qfo_coverage import arm, assess, check, verify_conversion
from replay_qfo import audit_scores, compare, preflight, score_qfo, write_json


def identity(run):
    meta = read(run/"manifest.json")
    package = Path(meta["package"])
    source = {str(p.relative_to(package)):digest(p) for p in package.rglob("*")
              if p.suffix in (".py", ".so")}
    if (not source or source != meta["code"] or len(set(meta["cpus"])) != 32
            or len(meta["inputs"]) != 78 or not meta["job"]):
        raise ValueError("Wrong build, panel or resources")
    path = run/"out"/TREE
    provenance = read(path/"provenance_manifest.json")
    results = provenance["results"]
    pairs = results["ortholog_pairs"]
    if (pairs <= 0 or results["checkpoint_hits"] or results["remapped_checkpoint_hits"]
            or results["species_tree_checkpoint_hit"]):
        raise ValueError("Empty or reused inference")
    return dict(run=str(run), manifest=digest(run/"manifest.json"), pairs=pairs,
                native=digest(path/"orthohmm_pairwise_orthologs.tsv"),
                provenance=digest(path/"provenance_manifest.json"))


def submission(folder, scores, native):
    pre = read(folder/"scoring_preflight.json")
    record = {**pre, **pre["stage"]}
    sizes = scores["conversion"]
    if (Path(record["filtered_pairs"]["path"]) != folder/"pairs.qfo.tsv"
            or record["command"] != scores["command"] or sizes["removed_mapping_pairs"] != 0
            or not (record["retained_pairs"] == record["total_pairs"] == native["pairs"]
                    == sizes["written_pairs"] == sizes["total_pairs"] == sizes["retained_pairs"])):
        raise ValueError("Scorer submission mismatch")
    check(record["filtered_pairs"])
    path = Path(native["run"])/"out"/TREE/"orthohmm_pairwise_orthologs.tsv"
    if digest(path) != native["native"]:
        raise ValueError("Inference changed after scoring")
    verify_conversion(path, record)
    return record


def verified(root, folder, inputs, evidence):
    report = read(folder/"assessment.json")
    if read(folder/"inputs.json") != inputs or report["inference"] != evidence:
        raise ValueError("Changed scoring inputs or inference")
    record = submission(folder, report["scores"], evidence["native"])
    checked = arm(root, folder/"qfo_scoring", record, report)
    return report["endpoints"], checked


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("archive", "control", "output"):
        parser.add_argument(key, type=Path)
    parser.add_argument("--protected", type=Path)
    parser.add_argument("--control-scores", type=Path)
    parser.add_argument("--readback", type=Path, help="Check completed assessment and write new audit")
    args = parser.parse_args()
    if bool(args.protected) != bool(args.control_scores):
        parser.error("Protected runs require --control-scores and vice versa")
    pin_cores(1 if args.readback else 8)
    root, control, out = (x.resolve() for x in (args.archive, args.control, args.output))
    index = "s" + os.environ["SLURM_JOB_ID"]
    if (args.readback or out).exists():
        raise FileExistsError(args.readback or out)
    inputs, _, _, _ = preflight(root, index)
    source, hashes = qfo_inputs(root)
    if (control/"out/protected.jsonl").exists():
        raise ValueError("Unexpected marker override for the control")
    evidence = dict(native=identity(control),
                    reference=fresh(control, gene_species(source, list(hashes)), hashes))
    reference = None
    if args.protected:
        reference, left = verified(root, args.control_scores.resolve(), inputs, evidence)
        candidate = args.protected.resolve()
        evidence = dict(native=identity(candidate), control=evidence["native"],
                        comparison=evaluate(root, control, candidate))
    native = evidence["native"]
    if args.readback:
        endpoints, right = verified(root, out, inputs, evidence)
        result = dict(inference=native, endpoints=endpoints, assessment=digest(out/"assessment.json"))
        if reference is not None:
            difference = compare(reference, endpoints)
            recorded = read(out/"assessment.json")
            if any(recorded[k] != v for k, v in difference.items()):
                raise ValueError("Recorded score difference changed")
            result.update(difference, functional=assess(left, right))
        write_json(args.readback, result)
    else:
        out.mkdir()
        write_json(out/"inputs.json", inputs)
        scores = score_qfo(root, Path(native["run"])/"out"/TREE, out, index)
        record = submission(out, scores, native)
        endpoints, audit = audit_scores(root, out/"qfo_scoring", record["participant"],
                                        native["pairs"], scores["scores"])
        result = dict(inference=evidence, endpoints=endpoints, audit=audit, scores=scores)
        if reference is not None:
            result.update(compare(reference, endpoints))
        write_json(out/"assessment.json", result)
    print(json.dumps({k:v for k,v in result.items() if k in ("endpoints", "delta", "failed_primary")}))


if __name__ == "__main__":
    main()
