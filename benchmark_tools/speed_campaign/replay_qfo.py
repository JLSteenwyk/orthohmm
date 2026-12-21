"""Validate the QfO 2020 corrected reference before phylogeny-only screening."""
import argparse
import json
import math
import os
from pathlib import Path
import shutil
import time

from profile_cli import digest, pin_cores
from alignment_screen import screen
from replay_orthobench import PRODUCTS, check_result
from orthohmm import phylogeny_pipeline as phy
from orthohmm.phylogeny import PhylogenyConfig
from benchmark_tools.prepare_ob_candidate_neighborhood import check
from benchmark_tools.run_membership_hillclimb import score_qfo, validate_partition, write_json
from benchmark_tools.qfo_summarize_scores import METRICS, metric_path, read_metric
from benchmark_tools.run_qfo_recovered_assessment import environment_records, require_darwin_work_path
from benchmark_tools.validate_qfo_native_assessment import validate_directory
from benchmark_tools.audit_qfo_fas_samples import read_sample, summarize as fas_summary
from benchmark_tools.audit_qfo_go_ec import read_raw

PANEL = "d8385c50426e690afd6d32f3c5302e678de6977c9841451d013201b0f75b564a"
ENVIRONMENT = "e86545fd04cb644ed642cf2a31b4993fb2225ca4c05743cd03e661db129e82bc"
CONTROL = "d5fea582e753aa6efb1421ba3ec0959d03ab31bc5b4d3d778e7370816c633e03"


def endpoints(folder, participant):
    result = {}
    for key, (path, mode) in METRICS.items():
        if mode != "f_score":
            continue
        file = metric_path(folder, path)
        data = json.loads(file.read_text())["datalink"]["inline_data"]
        row, = data["challenge_participants"]
        if row["participant_id"] != participant:
            raise ValueError("Wrong participant")
        axes = {data["visualization"][axis+"_axis"]: row["metric_"+axis] for axis in "xy"}
        if set(axes) != {"PPV", "TPR"} or not all(0 <= v <= 1 for v in axes.values()):
            raise ValueError("Invalid axes or scores")
        result[key] = dict(precision=axes["PPV"], recall=axes["TPR"],
                           f1=read_metric(file, mode), sha256=digest(file))
    return result


def functional(folder, native, submitted):
    evidence = {}
    for key in ("GO", "EC", "FAS"):
        row = native[key]["native_participant"]
        raw, = (folder/"results"/key).glob("*raw.txt.gz")
        if not 0 < row["metric_x"] <= submitted:
            raise ValueError("Invalid functional relation count")
        if key == "FAS":
            summary = fas_summary(read_sample(raw), row)
            n = summary["sample_pairs"]
        else:
            summary = read_raw(raw, key)
            n = summary["pairs"]
            # Six decimals per raw score and eight in the native aggregate.
            if n != row["metric_x"] or abs(summary["mean_from_rounded_raw"] - row["metric_y"]) > 5.051e-7:
                raise ValueError(f"{key} raw count or mean differs")
        evidence[key] = dict(score=row["metric_y"], raw_sha256=digest(raw),
                             scored_pairs=n, fraction_of_submitted=n/submitted, **summary)
    return evidence


def audit_scores(root, folder, participant, submitted, reported=None):
    reference = root/"qfo_benchmark/benchmark-webservice/reference_data"
    validated, paths = validate_directory(folder, participant, reference)
    native = validated["endpoints"]
    values = endpoints(folder, participant)
    scores = {k: v["score"] for k, v in native.items() if k in ("GO", "EC", "FAS")}
    for key, row in values.items():
        if row["f1"] != native[key.removesuffix(" F")]["score"]:
            raise ValueError(f"{key} differs from native scores")
        scores[key] = row["f1"]
    if reported is not None and reported != scores:
        raise ValueError("Reported scores disagree with native assessment")
    evidence = dict(submitted=submitted, native_records=len(validated["native_assessments"]),
                    swiss_families=validated["swiss_reference_families"],
                    files={str(p): digest(p) for p in paths},
                    functional=functional(folder, native, submitted))
    return values, evidence


def compare(before, after):
    delta = {}
    for name in ("VGNC F", "SwissTrees F", "TreeFam-A F"):
        values = {k: after[name][k] - before[name][k] for k in ("precision", "recall", "f1")}
        if not all(math.isfinite(v) for v in values.values()):
            raise ValueError("Nonfinite score change")
        delta[name] = values
    failed = [k for k in ("VGNC F", "SwissTrees F") if delta[k]["f1"] < -0.005 - 1e-12]
    return dict(delta=delta, failed_primary=failed)


def frozen(path, expected):
    if digest(path) != expected:
        raise ValueError(f"Reference changed: {path}")
    return json.loads(path.read_text())


def preflight(root, index):
    archive = root / "benchmarks/results/qfo_corrected_factorial_v1"
    manifest = frozen(archive/"manifest.json", PANEL)
    original = archive/"cells/p1_c1_r1/orthohmm_phylogeny"
    reference = json.loads((original/"provenance_manifest.json").read_text())
    files = [r["filename"] for r in reference["input_proteomes"]]
    source = root/"benchmarks/work/qfo_corrected_inputs_20260918"
    expected = {str(source/r["filename"]): r["sha256"] for r in reference["input_proteomes"]}
    if (len(expected) != len(files) or len(files) != 78 or
            expected != {r["path"]: r["sha256"] for r in manifest["input_fastas"]}):
        raise ValueError("Unexpected proteomes")
    arm = manifest["candidate_arms"]["p1_c1"]
    candidate, merges = arm["candidate_partition"], arm["membership_constraints"]
    if candidate["sha256"] != reference["input_cluster_sha256"]:
        raise ValueError("Unexpected candidate partition")
    for record in [*manifest["input_fastas"], candidate, merges]:
        check(record)
    constraints = json.loads(Path(merges["path"]).read_text())
    if len(constraints) != reference["membership_reconciliation"]["constraints"]:
        raise ValueError("Incomplete membership data")
    env = frozen(root/"benchmark_tools/results/qfo_assessment_environment_20260917.json",
                 ENVIRONMENT)
    records = environment_records(env)
    for record in records:
        check(record)
    overrides = env["environment_overrides"]
    if overrides.get("NXF_OFFLINE") != "true":
        raise ValueError("Scorer must run offline")
    tools = {}
    for command in (overrides["JAVA_CMD"], "/home/bizon/bin/nextflow", "singularity"):
        path = shutil.which(command)
        if not path:
            raise FileNotFoundError(command)
        tools[command] = digest(Path(path))
    work = root/"qfo_benchmark/w"/f"hc1_{index}"
    require_darwin_work_path(work)
    if work.exists():
        raise FileExistsError(work)
    control = frozen(root/"benchmarks/results/qfo_corrected_factorial_pairs_v1/p1_c1_r1/results.json", CONTROL)
    for key in ("native_input", "pairs", "filtered_pairs"):
        check(control[key])
    if (control["retained_pairs"] != control["total_pairs"] or
            control["retained_pairs"] != reference["results"]["ortholog_pairs"]):
        raise ValueError("Control submission count mismatch")
    scores, audit = audit_scores(root, root/"qfo_benchmark/scoring/corrected_factorial_7",
                                 control["participant"], control["retained_pairs"])
    receipt = dict(environment=ENVIRONMENT, records=len(records), tools=tools,
                   control=CONTROL, audit=audit,
                   panel=PANEL, files=files, reference=scores, candidate=candidate,
                   membership=merges, constraints=len(constraints))
    return receipt, original, source, constraints


def replay_evidence(out, screened):
    folder = out/"orthohmm_phylogeny"
    evidence = [folder/name for name in (*PRODUCTS, "provenance_manifest.json",
                "reconciliation_summary.json", "orthohmm_pairwise_orthologs_confidence.tsv")]
    evidence.append(out/"orthohmm_working_res/orthohmm_edges_clustered.txt")
    if screened:
        evidence.extend((out/"commands.jsonl", out/"policy.json"))
    return {str(path.relative_to(out)): digest(path) for path in evidence}


def verify_replay(out, replay):
    if replay_evidence(out, replay["policy"] is not None) != replay["evidence"]:
        raise ValueError("Replay evidence changed")
    if replay["policy"] is not None:
        if json.loads((out/"policy.json").read_text()) != replay["policy"]:
            raise ValueError("Alignment policy changed")


def infer(receipt, original, source, constraints, aligner, out, cpus, **options):
    reference = json.loads((original/"provenance_manifest.json").read_text())
    config = PhylogenyConfig(
        mode="reconcile", species_tree_mode="infer", species_tree_rooting="min_variance",
        root_duplication_rule="species_overlap", pair_orthology_rule="positive_paralogy",
        satellite_membership_rule="high_confidence_pair", aligner=aligner)
    for key in ("mode", "species_tree_mode", "species_tree_rooting",
                "root_duplication_rule", "pair_orthology_rule"):
        if reference[key] != getattr(config, key):
            raise ValueError(f"Changed inference settings: {key}")
    if reference["membership_reconciliation"]["policy"] != config.satellite_membership_rule:
        raise ValueError("Changed membership policy")
    candidate = Path(receipt["candidate"]["path"])
    work = out/"orthohmm_working_res"
    work.mkdir()
    prediction = work/"orthohmm_edges_clustered.txt"
    shutil.copyfile(candidate, prediction)
    if digest(prediction) != receipt["candidate"]["sha256"]:
        raise ValueError("Copied partition differs")
    start = time.monotonic()
    with screen(False, out, aligner, **options):
        phy.run_phylogeny_stage(str(source), str(out), receipt["files"], config,
                                cpu=len(cpus), membership_constraints=constraints)
    after = out/"orthohmm_phylogeny"
    elapsed = time.monotonic() - start
    result = json.loads((after/"reconciliation_summary.json").read_text())
    check_result(result, reference["results"])
    screened = any(options.values())
    evidence = replay_evidence(out, screened)
    return dict(stage_wall=elapsed, cpus=cpus, aligner=aligner, summary=result,
                policy=json.loads((out/"policy.json").read_text()) if screened else None,
                evidence=evidence,
                pipeline=digest(Path(phy.__file__)), partition=validate_partition(candidate, prediction),
                same_as_archive={k: digest(original/k) == evidence["orthohmm_phylogeny/"+k]
                                 for k in PRODUCTS})


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("archive", type=Path)
    p.add_argument("out", type=Path)
    operation = p.add_mutually_exclusive_group(required=True)
    operation.add_argument("--preflight", action="store_true")
    operation.add_argument("--aligner", help="Rebuild phylogeny from frozen candidates")
    operation.add_argument("--score", type=Path, help="Score a completed replay separately")
    policy = p.add_mutually_exclusive_group()
    policy.add_argument("--fast-mafft", action="store_true")
    policy.add_argument("--retree-two", action="store_true")
    policy.add_argument("--kalign", metavar="PATH")
    args = p.parse_args()
    if (args.fast_mafft or args.retree_two or args.kalign is not None) and args.aligner != "mafft":
        p.error("Alignment policies require --aligner mafft")
    if args.kalign is not None and not Path(args.kalign).is_absolute():
        p.error("Kalign requires an absolute path")
    cpus = pin_cores(1 if args.preflight else 8 if args.score else 32)
    args.out.mkdir()
    root, out = args.archive.resolve(), args.out.resolve()
    index = "s" + os.environ["SLURM_JOB_ID"]
    receipt, original, source, constraints = preflight(root, index)
    write_json(out/"inputs.json", receipt)
    if args.preflight:
        print(receipt["records"], receipt["reference"])
    elif args.aligner:
        replay = infer(receipt, original, source, constraints, args.aligner, out, cpus,
                       fast_mafft=args.fast_mafft, retree_two=args.retree_two,
                       alternative=("kalign", args.kalign) if args.kalign else None)
        write_json(out/"replay.json", replay)
        print(replay["same_as_archive"], replay["stage_wall"])
    else:
        if json.loads((args.score/"inputs.json").read_text()) != receipt:
            raise ValueError("Replay inputs no longer match")
        replay = json.loads((args.score/"replay.json").read_text())
        folder = args.score.resolve()/"orthohmm_phylogeny"
        verify_replay(args.score, replay)
        scores = score_qfo(root, folder, out, index)
        values, audit = audit_scores(root, out/"qfo_scoring", f"ohmm_hillclimb_r1_{index}",
                                     scores["conversion"]["retained_pairs"], scores["scores"])
        assessment = compare(receipt["reference"], values)
        write_json(out/"assessment.json", dict(scores=scores, endpoints=values, audit=audit,
                                               replay=replay, **assessment))
        print(assessment)


if __name__ == "__main__":
    main()
