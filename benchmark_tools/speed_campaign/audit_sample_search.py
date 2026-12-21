"""Read back a balanced A B B A sample_search trial without reusing results."""
import argparse
import json
from pathlib import Path

from profile_cli import digest, inputs, summarize


def audit(archive, runs, *, qfo=False):
    if qfo:
        from sample_search import qfo_inputs
        _, files = qfo_inputs(archive.resolve())
    else:
        _, files = inputs(archive, 12)
    names = sorted(files)
    pairs = [(a, names[(i+5) % len(names)]) for i, a in enumerate(names)]
    versions = {}
    reference = None
    result = []
    if len({run.resolve() for run in runs}) != 4:
        raise ValueError("Expected four independent runs")
    for arm, run in zip("ABBA", runs):
        info = json.loads((run/"manifest.json").read_text())
        if (info["inputs"] != files or list(map(tuple, info["pairs"])) != pairs
                or len(set(info["cpus"])) != 4):
            raise ValueError("Wrong sample or CPU count")
        search = Path(info["search"])
        code = {name: digest(search/name) for name in
                ("engine.py", "csrc/hmm_viterbi.so", "csrc/kmer_prefilter.so")}
        if info["code"] != code or versions.setdefault(arm, code) != code:
            raise ValueError("Build mismatch")
        report = summarize(run/"trace", len(names), expected_pairs=pairs)
        stages = report.pop("summed_worker_times")
        if len(report["raw_scores"]) != len(pairs):
            raise ValueError("Missing raw scores")
        if reference is None:
            reference = (info["count"], report)
        if reference != (info["count"], report):
            raise ValueError("Sample or scientific output changed")
        scored = sum(r["count"] for r in report["comparisons"])
        hits = sum(r["kept"] for r in report["comparisons"])
        backend = stages["batch_viterbi_multipair_c"]
        if backend["scored_pairs"] != scored:
            raise ValueError("Unexpected fallback")
        result.append(dict(run=run.name, arm=arm, candidates=scored, hits=hits,
                           width=backend["max_width"],
                           cpu={s: row["cpu"] for s, row in stages.items()}))
    if versions["A"] == versions["B"]:
        raise ValueError("Same build in both arms")
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("runs", nargs=4, type=Path)
    parser.add_argument("--qfo", action="store_true")
    args = parser.parse_args()
    print(json.dumps(audit(args.archive, args.runs, qfo=args.qfo), indent=2))
