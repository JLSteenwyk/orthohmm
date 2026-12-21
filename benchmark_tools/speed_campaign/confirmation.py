"""Materialize the untouched panel once, after the timing freeze and seed audit."""
import argparse
import hashlib
from itertools import product
import json
from pathlib import Path
import re
import subprocess
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT))

from benchmark_tools.prepare_simulation_panel import CONDITIONS, SEEDS, VARIABLE_SEEDS, _materialize
from panel_queue import checked, read
from profile_cli import digest


RESERVED = tuple(range(913754001, 913754011))
BASE = "376c0a706d7129a04faeef876ac1c3a993a8e10d"


def check_history(manifest, expected):
    if set(RESERVED).intersection(expected):
        raise ValueError("Prior seed collision")
    check_panel(manifest, expected)


def check_panel(manifest, expected):
    if manifest.get("seeds", list(expected)) != list(expected):
        raise ValueError("Changed historical seeds")
    for key, conditions in (("simulation_runs", set(CONDITIONS)),
                            ("datasets", set(CONDITIONS) | {"missing20", "uneven_taxa", "taxon_count_control"})):
        rows = manifest[key]
        if sorted((r["seed"], r["condition"]) for r in rows) != sorted(product(expected, conditions)):
            raise ValueError("Incomplete or altered historical panel")
    for run in manifest["simulation_runs"]:
        for mode in "TGS":
            if run["parameters"][mode]["values"]["SEED"] != str(run["seed"]):
                raise ValueError("Simulator seed differs from run label")


def build_digest(files):
    return hashlib.sha256(json.dumps(files, sort_keys=True).encode()).hexdigest()


def verify_review(review, freeze):
    if review["base"] != BASE or not re.fullmatch("[a-f0-9]{40}", review["new"]) or review["new"] == BASE:
        raise ValueError("Invalid application revisions")
    expected = {k: build_digest(freeze["identity"]["builds"][k]) for k in ("base", "new")}
    if review["builds"] != expected:
        raise ValueError("Reviewed builds differ from timing freeze")
    if review["prior_use"] is not False or not review["history_check"].strip():
        raise ValueError("Missing or adverse prior-use review")
    prior = review["manifests"]
    if len(prior) < 2:
        raise ValueError("Both historical panels required")
    for index, entry in enumerate(prior):
        path = Path(entry["path"])
        if not path.is_absolute() or digest(path) != entry["sha256"]:
            raise ValueError("Historical manifest changed")
        check_history(read(path), SEEDS if index == 0 else VARIABLE_SEEDS)


def prepare(timing, review_path, source):
    review = read(review_path)
    freeze = checked(timing, review["timing_sha256"])
    verify_review(review, freeze)
    git = ["git", "-C", str(ROOT)]
    if subprocess.check_output([*git, "status", "--porcelain"]):
        raise ValueError("Require a clean research checkout")
    revision = subprocess.check_output([*git, "rev-parse", "HEAD"], text=True).strip()
    if revision != review["research"]:
        raise ValueError("Unexpected research revision")
    # Exclusive creation, including on an interrupted attempt. No replacement draws.
    destination = timing / "confirmation"
    confirmation = dict(review=review, review_sha256=digest(review_path),
                        timing=str(timing), protocol_sha256=digest(HERE / "PROTOCOL.md"))
    _materialize(source, destination, "speed_confirmation_v1", RESERVED, confirmation)
    return digest(destination / "manifest.json")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("timing", type=Path)
    parser.add_argument("review", type=Path)
    parser.add_argument("source", type=Path)
    args = parser.parse_args()
    print(prepare(args.timing.resolve(), args.review, args.source))
