"""Trace QfO functional score coverage back to native submissions, not new scoring."""
import argparse
import hashlib
import json
from pathlib import Path

from benchmark_tools.compare_qfo_scored_pairs import compare, read_scores
from benchmark_tools.compare_native_qfo_functional_pairs import fas_overlap
from benchmark_tools.readback_native_qfo_functional_pairs import joined
from replay_qfo import CONTROL, audit_scores, check, digest, frozen, read_sample, verify_replay
from qfo_benchmark.og_to_pairwise import _strip_to_uniprot

SEQ = "1be68698d8a42d8405724ea90ad17488eccc526ed5843b4116a2d2ed8e87f07a"
METRICS = ("GO", "EC", "FAS")


def submission(path, wanted, expected):
    # Keep only pairs scored by at least one arm. Check both orientations.
    seen = set()
    n = 0
    with path.open() as stream:
        for n, line in enumerate(stream, 1):
            a, b = line.rstrip("\n").split("\t")
            if not a or not b or a == b:
                raise ValueError("Invalid submitted pair")
            pair = (a, b) if a < b else (b, a)
            if pair in wanted:
                if pair in seen:
                    raise ValueError("Repeated assessed pair in submission")
                seen.add(pair)
    if n != expected:
        raise ValueError("Submission count differs")
    return seen


def coverage(left, right, submitted_left, submitted_right):
    if not left.keys() <= submitted_left or not right.keys() <= submitted_right:
        raise ValueError("Scored pair absent from own submission")
    shared = left.keys() & right.keys()

    def counts(scores, other):
        only = scores.keys() - shared
        missing = len(only - other)
        return dict(scored=len(scores), submitted_by_this_arm_only=missing,
                    submitted_by_both_scored_only_here=len(only)-missing)
    return dict(both_scored=len(shared), left=counts(left, submitted_right),
                right=counts(right, submitted_left))


def verify_conversion(native, record):
    """Regenerate the canonical accession stream in native row order."""
    h = hashlib.sha256()
    n = 0
    with native.open() as stream:
        if next(stream, "").rstrip("\n") != "gene_a\tspecies_a\tgene_b\tspecies_b":
            raise ValueError("Unexpected native pair header")
        for n, line in enumerate(stream, 1):
            gene, taxon, other, species = line.rstrip("\n").split("\t")
            a, b = sorted((_strip_to_uniprot(gene), _strip_to_uniprot(other)))
            if not a or a == b or taxon == species:
                raise ValueError("Invalid cross-species pair")
            h.update(f"{a}\t{b}\n".encode())
    if n != record["retained_pairs"] or h.hexdigest() != record["filtered_pairs"]["sha256"]:
        raise ValueError("Native conversion differs")


def archived(root, seq):
    cell, index, sha = ("p1_c0_r0", 4, SEQ) if seq else ("p1_c1_r1", 7, CONTROL)
    source = root/"benchmarks/results/qfo_corrected_factorial_pairs_v1"/cell/"results.json"
    record = frozen(source, sha)
    if not seq:
        check(record["native_input"])
        verify_conversion(Path(record["native_input"]["path"]), record)
    return arm(root, root/f"qfo_benchmark/scoring/corrected_factorial_{index}", record)


def replay(root, folder, scored):
    execution = json.loads((folder/"replay.json").read_text())
    verify_replay(folder, execution)
    assessment = json.loads((scored/"assessment.json").read_text())
    inputs = json.loads((scored/"inputs.json").read_text())
    if (inputs != json.loads((folder/"inputs.json").read_text()) or inputs["control"] != CONTROL
            or execution != assessment["replay"]):
        raise ValueError("Assessment and replay differ")
    pre = json.loads((scored/"scoring_preflight.json").read_text())
    pairs = pre["stage"]["filtered_pairs"]
    if (Path(pairs["path"]) != scored/"pairs.qfo.tsv" or
            pre["retained_pairs"] != execution["summary"]["ortholog_pairs"] or
            pre["command"] != assessment["scores"]["command"]):
        raise ValueError("Assessment submission mismatch")
    record = {**pre, **pre["stage"]}
    verify_conversion(folder/"orthohmm_phylogeny/orthohmm_pairwise_orthologs.tsv", record)
    return arm(root, scored/"qfo_scoring", record, assessment)


def arm(root, folder, record, assessment=None):
    submitted = record["retained_pairs"]
    if not submitted or submitted != record["total_pairs"]:
        raise ValueError("Unexpected mapping loss")
    check(record["filtered_pairs"])
    participant = record["participant"]
    values, audit = audit_scores(root, folder, participant, submitted,
                                 assessment["scores"]["scores"] if assessment else None)
    if assessment and (audit != assessment["audit"] or values != assessment["endpoints"]):
        raise ValueError("Endpoint readback differs")
    raw, scores = {}, {}
    for metric in METRICS:
        path, = (folder/"results"/metric).glob("*raw.txt.gz")
        raw[metric] = path
        if digest(path) != audit["functional"][metric]["raw_sha256"]:
            raise ValueError("Changed raw data")
        scores[metric] = read_sample(path) if metric == "FAS" else read_scores(path, metric)
    evidence = dict(participant=participant, submitted=submitted, pairs=record["filtered_pairs"],
                    functional=audit["functional"])
    return evidence, raw, scores


def assess(left, right):
    arms = left, right
    wanted = set()
    for _, _, scores in arms:
        for table in scores.values():
            wanted.update(table)
    submissions = [submission(Path(a["pairs"]["path"]), wanted, a["submitted"])
                   for a, _, _ in arms]
    results = {}
    for metric in METRICS:
        tables = [s[metric] for _, _, s in arms]
        counts = coverage(*tables, *submissions)
        sql = joined(left[1][metric], right[1][metric], metric)
        detail = fas_overlap(*tables) if metric == "FAS" else compare(*tables)
        if (sql["shared_pairs"] != counts["both_scored"] or
                sql["differing_shared_pairs"] != detail["shared_pairs_with_different_serialized_scores"]):
            raise ValueError("Independent pair join differs")
        for key, (a, raw, _) in zip(("left", "right"), arms):
            endpoint = a["functional"][metric]
            if (sql[key+"_pairs"] != counts[key]["scored"] or
                    counts[key]["scored"] != endpoint["scored_pairs"] or
                    digest(raw[metric]) != endpoint["raw_sha256"]):
                raise ValueError("Scored pair inventory differs")
        results[metric] = dict(coverage=counts, overlap=detail)
    for a, _, _ in arms:
        check(a["pairs"])
    return dict(left=left[0], right=right[0], results=results,
                scope="Descriptive scored-pair overlap; FAS samples, not complete eligibility sets.")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("archive", type=Path)
    p.add_argument("output", type=Path)
    group = p.add_mutually_exclusive_group(required=True)
    group.add_argument("--archived-seq", action="store_true")
    group.add_argument("--replay", nargs=2, type=Path, metavar=("REPLAY", "SCORED"))
    args = p.parse_args()
    root = args.archive.resolve()
    left = (archived(root, True) if args.archived_seq else
            replay(root, *(path.resolve() for path in args.replay)))
    result = assess(left, archived(root, False))
    with args.output.open("x") as stream:
        json.dump(result, stream, indent=2, sort_keys=True, allow_nan=False)
        stream.write("\n")
    print(digest(args.output))
