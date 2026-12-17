"""Bind the six matched comparator runs to current Slurm accounting and receipts."""

import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path
import subprocess

from benchmark_tools.prepare_ob_candidate_neighborhood import record


RUNS = (
    ("broccoli", "OrthoBench", 24580, None, "broccoli-orthobench-ob12/scored-overlap-v2.json"),
    ("broccoli", "QfO", 24599, 24600, "assessment-broccoli-qfo2020-r2/scores.json"),
    ("broccoli", "ThreeKingdoms", 24583, 24594, "scores-broccoli-ThreeKingdoms.json"),
    ("hieranoid", "OrthoBench", 24601, 24602, "scores-hieranoid-OrthoBench-r2.json"),
    ("hieranoid", "QfO", 91874, 91875, "assessment-hieranoid-qfo2020-r4/scores.json"),
    ("hieranoid", "ThreeKingdoms", 24591, 24596, "scores-hieranoid-ThreeKingdoms.json"),
)
RETRIES = {
    24599: (24584, 24597, "broccoli-qfo2020",
            "Four step-3 workers hit the 96 GiB cgroup limit, leaving the process pool stalled.",
            ("native.log", "slurm-job-24584-oom.log")),
    24601: (24590, 24595, "hieranoid-orthobench",
            "A consensus worker exited when BioPerl rejected the legacy MUSCLE alignment of a long group.",
            ("native.log", "native/mkad/log/mkad.hieranoid.log.job2", "tmp/Qj71_1nK2r")),
    82397: (24592, 24598, ".",
            "Seven-day time limit during Node22. Retry in a new directory from 71 verified nodes.",
            ("hieranoid-qfo-24592.log", "hieranoid-qfo2020/native.log",
             "hieranoid-qfo2020/native/mkad/log/mkad.hieranoid.log")),
    86729: (82397, 82398, ".",
            "Stopped at Node5: 64 IDs denoted different sequences in the two search inputs. "
            "Retry with prefix-free internal labels and only unchanged subtrees.",
            ("hieranoid-qfo-r2-82397.log", "hieranoid-qfo2020-r2/guide.nwk",
             "hieranoid-qfo2020-r2/native/mkad/nodes/Node5/Node6.fa",
             "hieranoid-qfo2020-r2/native/mkad/nodes/Node5/Node9.fa")),
    91874: (86729, 86730, "hieranoid-qfo2020-r3",
            "Three root workers started before the shared BLAST index was ready. "
            "Retry the root after synchronous database preparation and check all search passes.",
            ("native.log", "native/mkad/log/mkad.benchmark.times",
             *(f"native/mkad/log/mkad.hieranoid.log.job{i}" for i in (2, 3, 4)))),
}


def accounting(jobs):
    fields = "JobIDRaw,State,ExitCode,Elapsed,NodeList,AllocCPUS"
    report = subprocess.check_output(["sacct", "-X", "-n", "-P", "-j",
        ",".join(map(str, sorted(jobs))), "-o", fields], text=True)
    rows = {}
    for line in report.splitlines():
        row = dict(zip(fields.split(","), line.split("|"), strict=True))
        key = int(row["JobIDRaw"])
        if key in rows:
            raise ValueError(f"Ambiguous Slurm accounting for {key}")
        rows[key] = row
    if set(rows) != jobs:
        raise ValueError(f"Missing Slurm accounting for {sorted(jobs - rows.keys())}")
    return rows


def completed(row):
    return row["State"] == "COMPLETED" and row["ExitCode"] == "0:0" and row["NodeList"] == "bizon"


def snapshot(root):
    jobs = {i for row in RUNS for i in row[2:4] if i}
    observed = accounting(jobs | {job for previous in RETRIES.values() for job in previous[:2]})
    runs = []
    for method, dataset, job, score, relative in RUNS:
        result = root / relative
        native = observed[job]
        scoring = observed[score] if score else None
        row = dict(method=method, dataset=dataset, job=job, scoring_job=score,
                   inference_accounting=native, scoring_accounting=scoring)
        inferred = completed(native)
        attempt = job
        while attempt in RETRIES:
            previous, previous_score, original, reason, names = RETRIES[attempt]
            row.setdefault("previous_attempts", []).insert(0, {
                "inference_accounting": observed[previous], "scoring_accounting": observed[previous_score],
                "reason": reason, "evidence": [record(root / original / name) for name in names],
            })
            attempt = previous
        if job == 24580:
            # Exit 3 was the post-inference partition-only overlap gate.
            timing = root / "broccoli-orthobench-ob12/time.txt"
            inferred = (native["State"] == "FAILED" and native["ExitCode"] == "3:0"
                        and native["NodeList"] == "bizon"
                        and timing.read_text().strip().endswith("Exit status: 0"))
            row["native_timing"] = record(timing)
        if inferred and (scoring is None or completed(scoring)) and result.is_file():
            row.update(status="validated", receipt=record(result))
        else:
            note = f"Inference job {job}: {native['State']}"
            if scoring is not None:
                note += f"; scoring job {score}: {scoring['State']}"
            row.update(status="pending", reason=note + "; no validated score yet.")
        runs.append(row)
    return {"runs": runs}


def portable(ledger, directory):
    """Archive exact scoring receipts, not the predictions or input proteomes."""
    runs = []
    for row in ledger["runs"]:
        if row["status"] != "validated":
            runs.append(row)
            continue
        source = row["receipt"]
        payload = Path(source["path"]).read_bytes()
        if len(payload) != source["bytes"] or sha256(payload).hexdigest() != source["sha256"]:
            raise ValueError("Score receipt changed during export")
        name = f"{row['method']}-{row['dataset']}.json.gz"
        with (directory / name).open("xb") as stream:
            stream.write(gzip.compress(payload, mtime=0))
        runs.append(dict(row, receipt={**source, "path": name}))
    return {"runs": runs, "receipt_format": "relative-gzip-uncompressed-sha256"}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run_directory", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--portable", action="store_true",
                        help="Bundle checksummed scoring receipts beside the output ledger")
    args = parser.parse_args()
    ledger = snapshot(args.run_directory.resolve())
    if args.portable:
        if args.output.exists():
            raise FileExistsError(args.output)
        args.output.parent.mkdir(parents=True, exist_ok=True)
        ledger = portable(ledger, args.output.parent)
    with args.output.open("x") as stream:
        json.dump(ledger, stream, indent=2, sort_keys=True)
        stream.write("\n")
