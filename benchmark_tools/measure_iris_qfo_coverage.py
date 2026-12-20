"""Recount distinct QfO accessions with a retained partner for Figure S6."""

import argparse
from collections import Counter
import gzip
from hashlib import sha256
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "benchmark_tools/results"
PANEL = RESULTS / "matched_comparator_panel_final_20261219"


def sources(inputs):
    from benchmark_tools.prepare_ob_candidate_neighborhood import check
    from benchmark_tools.run_simulation_methods import read_frozen

    manifest = read_frozen(
        RESULTS / "qfo_corrected_comparison_20260926_v7/manifest.json",
        "042aa221d01554114a1b0b413ca3e2ff56dad5f8c06362c69a1bf49f2de642fc",
    )
    for row in manifest["methods"]:
        if row["status"] != "admitted" or row["removed_mapping_pairs"]:
            raise ValueError("Unverified QfO predictions")
        check(row["conversion"])
        raw = json.loads(Path(row["conversion"]["path"]).read_text())
        yield row["key"], raw["filtered_pairs"], row["retained_pairs"], None
    ledger = read_frozen(
        PANEL / "ledger.json", "7a6398657cd2a13dae1dfd158cbdd903dc17ec029e56de7e63952dd70dac16fd"
    )
    for row in ledger["runs"]:
        if row["dataset"] != "QfO":
            continue
        receipt = row["receipt"]
        raw = gzip.decompress((PANEL / receipt["path"]).read_bytes())
        if sha256(raw).hexdigest() != receipt["sha256"] or row["status"] != "validated":
            raise ValueError("Changed QfO receipt")
        parsed = json.loads(raw)
        if parsed["inputs"] != inputs:
            raise ValueError("Different QfO inputs")
        stage = parsed["stage"]
        yield row["method"], stage["filtered_pairs"], stage["mapped_pairs"], stage["coverage"]


def measure(path, owners, expected_pairs):
    # One accession can participate in many pairs. Mark both ends of each retained edge.
    digest = sha256()
    covered = set()
    n = 0
    with Path(path["path"]).open("rb") as handle:
        for line in handle:
            digest.update(line)
            a, b = line.rstrip(b"\r\n").split(b"\t")
            if owners[a] == owners[b]:
                raise ValueError("Same-species relation")
            covered.add(a)
            covered.add(b)
            n += 1
    if n != expected_pairs or digest.hexdigest() != path["sha256"]:
        raise ValueError("Pair count or hash does not match admission")
    return Counter(owners[k] for k in covered)


def export(target):
    from benchmark_tools.assess_matched_comparator_qfo import qfo_inputs, save

    if target.exists():
        raise FileExistsError(target)
    owner_ids, inputs = qfo_inputs(ROOT)
    owners = {k.encode("ascii"): v for k, v in owner_ids.items()}
    totals = Counter(owners.values())
    rows = {}
    for key, record, n, previous in sources(inputs):
        counts = measure(record, owners, n)
        if previous is not None:
            check_rows = [
                {"species": k, "covered": counts[k], "total": totals[k]} for k in sorted(totals)
            ]
            if (
                check_rows != previous["species_proteins"]
                or sum(counts.values()) != previous["covered_proteins"]
            ):
                raise ValueError("Different matched coverage")
        rows[key] = {
            "pairs": n,
            "sha256": record["sha256"],
            "proteins": sum(counts.values()),
            "by_proteome": [counts[k] for k in sorted(totals)],
        }
        print(key, n, sum(counts.values()), flush=True)
    if len(rows) != 10 or len(totals) != 78 or sum(totals.values()) != 984137:
        raise ValueError("Incomplete assessment")
    save(
        target,
        {
            "inputs": {Path(r["path"]).stem: r["sha256"] for r in inputs},
            "species_order": sorted(totals),
            "sizes": [totals[k] for k in sorted(totals)],
            "methods": rows,
        },
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    export(parser.parse_args().output)
