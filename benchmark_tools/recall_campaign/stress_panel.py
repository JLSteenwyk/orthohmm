"""R172 paired high-turnover development challenge, separate from R149-152."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import json
import os

from reserve_panel import WORK, REC, generate, digest, generate_one, read

SEEDS = tuple(range(73261701, 73261711))
CONDITIONS = ("turnover", "divergent_turnover")
ROOT = REC / "simulation/stress"


def adjust(params):
    params["T"]["TOTAL_LINEAGES"] = "16"
    params["G"].update(DUPLICATION="f:20", LOSS="f:16")
    return params


def materialize():
    original = generate.parameter_sets

    def with_turnover(defaults, seed, condition, **kwargs):
        params = original(defaults, seed, condition, **kwargs)
        return adjust(params) if condition in CONDITIONS else params

    try:
        generate.parameter_sets = with_turnover
        generate._materialize(WORK / "Zombi_publication_candidate", ROOT,
                              "variable_length_v2", SEEDS,
                              dict(stage="stress", source=digest(__file__),
                                   executed=list(CONDITIONS), selection="development_only"))
    finally:
        generate.parameter_sets = original
    return digest(ROOT / "manifest.json")


def history(label):
    path = ROOT / "native" / label
    return {str(p.relative_to(path)): digest(p) for stage in ("T", "G")
            for p in sorted((path / stage).rglob("*")) if p.is_file()
            and p.name not in set(generate.DEFAULTS.values()) and "Parameters" not in p.parts}


def run(sha):
    manifest = ROOT / "manifest.json"
    data = read(manifest)
    if digest(manifest) != sha or data["confirmation"]["source"] != digest(__file__):
        raise ValueError("Simulation source changed")
    labels = [r["label"] for r in data["simulation_runs"] if r["condition"] in CONDITIONS]
    rows = [r for r in data["datasets"] if r["condition"] in CONDITIONS]
    expected = {f"{c}_{s}" for c in CONDITIONS for s in SEEDS}
    if len(labels) != 20 or set(labels) != expected or len(rows) != 20:
        raise ValueError("Incorrect panel")
    workers = int(os.environ["SLURM_CPUS_PER_TASK"])
    if not 1 <= workers <= len(os.sched_getaffinity(0)):
        raise ValueError("Invalid worker count")
    with ThreadPoolExecutor(max_workers=workers) as pool:
        checks = dict(zip(labels, pool.map(lambda x: generate_one(ROOT, manifest, sha, x), labels)))
    histories = {}
    for seed in SEEDS:
        a, b = [f"{c}_{seed}" for c in CONDITIONS]
        parts = history(a)
        if not parts or parts != history(b):
            raise ValueError(f"Evolutionary history not paired: {seed}")
        histories[a] = dict(same=b, n=len(parts))
    for row in rows:
        if row["parent"] != f"{row['condition']}_{row['seed']}" or row["parent"] not in checks:
            raise ValueError("Wrong seed")
        row["truth_sha256"] = digest(row["truth"])
    record = dict(stage="stress", datasets=rows, manifest=sha, generation=checks,
                  history=histories, runner=digest(__file__), job=os.environ["SLURM_JOB_ID"])
    with (ROOT / "verified.json").open("x") as f:
        json.dump(record, f, indent=2, sort_keys=True)
    print("verified", len(rows), digest(ROOT / "verified.json"))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--continue-sha")
    args = parser.parse_args()
    sha = args.continue_sha or materialize()
    print("manifest", sha, flush=True)
    run(sha)
