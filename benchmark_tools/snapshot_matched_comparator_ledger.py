"""Bind the six matched comparator runs to current Slurm accounting and receipts."""

import argparse
import json
from pathlib import Path
import subprocess

from benchmark_tools.prepare_ob_candidate_neighborhood import record


RUNS = (
    ("broccoli", "OrthoBench", 24580, None, "broccoli-orthobench-ob12/scored-overlap-v2.json"),
    ("broccoli", "QfO", 24599, 24600, "assessment-broccoli-qfo2020-r2/scores.json"),
    ("broccoli", "ThreeKingdoms", 24583, 24594, "scores-broccoli-ThreeKingdoms.json"),
    ("hieranoid", "OrthoBench", 24590, 24595, "scores-hieranoid-OrthoBench.json"),
    ("hieranoid", "QfO", 24592, 24598, "assessment-hieranoid-qfo2020/scores.json"),
    ("hieranoid", "ThreeKingdoms", 24591, 24596, "scores-hieranoid-ThreeKingdoms.json"),
)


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
    observed = accounting(jobs | {24584, 24597})
    runs = []
    for method, dataset, job, score, relative in RUNS:
        result = root / relative
        native = observed[job]
        scoring = observed[score] if score else None
        row = dict(method=method, dataset=dataset, job=job, scoring_job=score,
                   inference_accounting=native, scoring_accounting=scoring)
        inferred = completed(native)
        if job == 24599:
            original = root / "broccoli-qfo2020"
            row["previous_attempts"] = [{
                "inference_accounting": observed[24584], "scoring_accounting": observed[24597],
                "reason": "Four step-3 workers hit the 96 GiB cgroup limit, leaving the process pool stalled.",
                "evidence": [record(original / name) for name in
                             ("native.log", "slurm-job-24584-oom.log")],
            }]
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


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run_directory", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    ledger = snapshot(args.run_directory.resolve())
    with args.output.open("x") as stream:
        json.dump(ledger, stream, indent=2, sort_keys=True)
        stream.write("\n")
