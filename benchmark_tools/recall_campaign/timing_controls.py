"""R178. Independently re-admit the existing matched 4/8/12 comparison."""
import json
import os
import sys

from common import ARCHIVE, HERE, PIN, REC, SPEED, digest, read, timed, write
from report import table

sys.path.insert(0, str(HERE.parent / "speed_campaign"))
import panel_design as panel

PANEL = SPEED / "head35/panel"
REPORT_SHA = "78e1bcc96fa64e6b0482a6f9d507174022c7389f4e5027d41ddaade3bfe4fc6d"
MEASURES = ("wall_s", "cpu_s", "other_busy_cores", "busy_siblings", "utilization",
            "peak_rss_bytes", "peak_anon_bytes", "task_memory_peak_bytes", "samples_sha256")
OUTPUTS = ("genes", "groups", "partition", "tree", "pairs", "events", "output",
           "pair_set", "rooted_topology", "mcl", "distinct_pairs", "scientific_files")


def compact(directory, row, source):
    output = {key: row[key] for key in MEASURES}
    output.update({key: row.get(key) for key in OUTPUTS})
    stages = []
    for style in ("stages_wall_s", "stages_elapsed_s"):
        for stage, value in row.get(style, {}).items():
            stages.append(dict(source=source, job=row["job"], definition=style, stage=stage, seconds=value))
    record = dict(source=source, block=row["block"], size=row["size"], method=row["method"], job=row["job"],
                  manifest=digest(directory/"manifest.json"), resources=digest(directory/"resources.json"),
                  validation=digest(directory/"validation.json"), **output)
    return record, stages


def controls(dest):
    dest.mkdir()
    clock = {}
    with timed(clock, "audit"):
        report = PANEL / "report-101939.json"
        if (digest(PANEL / "freeze.json") != PIN["panel_sha256"] or digest(report) != REPORT_SHA
                or not read(PANEL / "freeze.json")["spec"]["head_to_head"]):
            raise ValueError("Wrong timing panel")
        data = panel.read_runs(ARCHIVE, PANEL, 3)
        if len(data) != 36:
            raise ValueError("Incomplete panel")
        summary = panel.summarize(data, True)
        # Block numbers occur as nested integer keys, also serialized as strings.
        if json.loads(json.dumps(summary, allow_nan=False)) != read(report):
            raise ValueError("Different resource summary")
    records, stages = [], []
    for r in data:
        if r["method"].startswith("of-") and "Starting OrthoFinder v3.1.5" not in r["stages_elapsed_s"]:
            raise ValueError("Unverified OrthoFinder version")
        if r["method"].startswith("new-") and any(r["baseline_differences"]):
            raise ValueError("Changed baseline outputs")
        entry, times = compact(PANEL / r["directory"], r, "prior_matched")
        records.append(entry)
        stages.extend(times)
    table(dest / "controls.tsv", records)
    table(dest / "stages.tsv", stages)
    write(dest / "verified.json", dict(dataset="timing", job=os.environ["SLURM_JOB_ID"], clock=clock,
          script=digest(__file__), report=REPORT_SHA, freeze=PIN["panel_sha256"],
          files={p.name:digest(p) for p in dest.iterdir()}))


if __name__ == "__main__":
    controls(REC/"results/R178b-timing")
