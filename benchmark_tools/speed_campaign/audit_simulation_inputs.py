"""Read back paired simulation inputs before any confirmation inference."""
import argparse
import json
from pathlib import Path

from Bio import SeqIO

from confirmation import (RESERVED, VARIABLE_SEEDS, check_panel, checked, digest, read,
                          verify_review)
from benchmark_tools.assemble_simulation_results import input_universe
from benchmark_tools.run_simulation_generation import verify_file
from benchmark_tools.run_simulation_methods import read_frozen, verify_inputs
from benchmark_tools.simulation_conditions import canonical_pairs
from benchmark_tools.zombi_truth import check_family_lengths


DERIVED = ("missing20", "uneven_taxa", "taxon_count_control")
DEVELOPMENT = "806aa1e5f6976c323ff2f6641dd88e25264e7417749e7d77565294666aee776b"


def check_design(panel, manifest, seeds):
    check_panel(manifest, seeds)
    pairs = [(row["first"], row["second"]) for row in manifest["history_equivalence_checks"]]
    expected = {(a+"_"+str(s), b+"_"+str(s)) for s in seeds for a, b in
                (("baseline", "divergent"), ("turnover", "divergent_turnover"))}
    if len(pairs) != len(expected) or set(pairs) != expected:
        raise ValueError("Missing, cross-seed or incorrect history pair")
    for run in manifest["simulation_runs"]:
        label = f"{run['condition']}_{run['seed']}"
        if label != run["label"] or Path(run["native_output"]) != panel/"native"/label:
            raise ValueError("Wrong simulation label or origin")
    for row in manifest["datasets"]:
        name, seed = row["condition"], str(row["seed"])
        parent = ("baseline" if name in DERIVED else name)+"_"+seed
        root = panel/"derived"/seed/name if name in DERIVED else panel/"prepared"/parent
        if (row["parent"] != parent or Path(row["truth"]) != root/"truth.json"
                or Path(row["input"]) != root/"input"):
            raise ValueError("Dataset points to the wrong simulation")


def check_truth(truth, records, mapping):
    owners, species = input_universe(records, truth)
    sequences = {}
    for item in records:
        for row in SeqIO.parse(item["absolute_path"], "fasta"):
            sequences[row.id] = (owners[row.id], row.seq)
    lengths = check_family_lengths(sequences, mapping)
    annotated = [gene for family, genes in truth["families"].items() for gene in genes
                 if gene.startswith("F"+family+"__")]
    if (len(annotated) != sum(map(len, truth["families"].values()))
            or len(annotated) != len(owners) or set(annotated) != set(owners)):
        raise ValueError("Family labels do not partition the input")
    pairs, duplicates = canonical_pairs(truth["ortholog_pairs"], owners)
    if duplicates or any(a.partition("__")[0] != b.partition("__")[0] for a, b in pairs):
        raise ValueError("Duplicate or cross-family truth pair")
    return dict(species=len(species), pairs=len(pairs), lengths=lengths)


def check_dataset(panel, manifest, checksum, row, mapping):
    verified = verify_inputs(row, manifest, panel, checksum)
    if verified["status"] == "inapplicable" and row["condition"] in DERIVED:
        return dict(status="inapplicable", reason=verified["reason"])
    if verified["status"] != "ready":
        raise ValueError("Unverified native dataset")
    truth = read(Path(row["truth"]))
    if row["condition"] in DERIVED:
        if truth["condition"] != row["condition"]:
            raise ValueError("Wrong derived condition")
        files = truth["inputs"]
    else:
        files = truth["prepared_inputs"]
        path = panel/"family_lengths"/f"{row['seed']}.json"
        if truth["family_length_assignment"]["absolute_path"] != str(path):
            raise ValueError("Wrong length map")
        verify_file(path, truth["family_length_assignment"])
    folder = Path(row["truth"]).parent
    expected = {str(folder/r["path"]):r["sha256"] for r in files}
    if len(expected) != len(files) or expected != {
            r["absolute_path"]:r["sha256"] for r in verified["inputs"]}:
        raise ValueError("Truth and generation input records disagree")
    stats = check_truth(truth, verified["inputs"], mapping)
    if row["condition"] not in DERIVED and stats["lengths"] != truth["family_length_validation"]:
        raise ValueError("Length verification changed")
    return dict(status="ready", truth=verified["truth"]["sha256"], inputs=expected, **stats)


def audit(panel, checksum, development):
    manifest = read_frozen(panel/"manifest.json", checksum)
    if development:
        if checksum != DEVELOPMENT or manifest["panel_variant"] != "variable_length_v2":
            raise ValueError("Unknown development panel")
        seeds = VARIABLE_SEEDS
    else:
        if manifest["panel_variant"] != "speed_confirmation_v1":
            raise ValueError("Not the frozen confirmation panel")
        identity = manifest["confirmation"]
        timing = Path(identity["timing"])
        if (panel != timing/"confirmation"
                or identity["protocol_sha256"] != digest(Path(__file__).with_name("PROTOCOL.md"))):
            raise ValueError("Confirmation location or protocol changed")
        review = identity["review"]
        verify_review(review, checked(timing, review["timing_sha256"]))
        seeds = RESERVED
    check_design(panel, manifest, seeds)
    records = {x["path"]: x for x in manifest["extra_inputs"]}
    if len(records) != len(seeds) or len(records) != len(manifest["extra_inputs"]):
        raise ValueError("Expected one length file per seed")
    mappings = {}
    for seed in seeds:
        name = f"family_lengths/{seed}.json"
        verify_file(panel/name, records[name])
        data = read(panel/name)
        if data["seed"] != seed or set(data["lengths"]) != set(map(str, range(1, 101))):
            raise ValueError("Wrong length map seed or family IDs")
        mappings[seed] = data
    cases = {f"{r['condition']}_{r['seed']}": check_dataset(
        panel, manifest, checksum, r, mappings[r["seed"]]) for r in manifest["datasets"]}
    return dict(manifest=checksum, variant=manifest["panel_variant"], cases=cases,
                history_pairs=len(manifest["history_equivalence_checks"]))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("panel", type=Path)
    parser.add_argument("checksum")
    parser.add_argument("output", type=Path)
    parser.add_argument("--development", action="store_true")
    args = parser.parse_args()
    report = audit(args.panel.resolve(), args.checksum, args.development)
    with args.output.open("x") as handle:
        json.dump(report, handle, indent=2, sort_keys=True, allow_nan=False)
    print(digest(args.output), sum(x["status"] == "ready" for x in report["cases"].values()))
