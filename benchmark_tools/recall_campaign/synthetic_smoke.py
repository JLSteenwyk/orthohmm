"""R717: two installed-wheel invocations on regenerated input, no cache reuse."""
import os
import subprocess
import sys
import time

from common import REC, digest, task_cpus, write
import wheel_replay as wheel
from report import table
import simulate_check as sim
import standalone_check
import synthetic_pairs as pairs


def run(name):
    if task_cpus() != 4:
        raise ValueError("Expected four physical cores")
    dest = REC / "results" / name
    dest.mkdir()
    folder = REC / "results/R715-final"
    row, = [r for r in sim.verify(folder, "final")
            if r["seed"] == 73261205 and r["condition"] == "divergent_turnover"]
    reference = pairs.labels(folder, row)
    src = folder / row["truth_path"]
    directory = src.parent / "input"
    _, env, build = wheel.verified_root(dest, "native", 4, True)
    label = f"{row['condition']}_{row['seed']}"
    base, = [p for p in (REC / "results").glob("R150p*-final") if (p / label).is_dir()]
    results = []
    for mode in ("seq", "phy"):
        child = dest / mode
        child.mkdir()
        out = child / "out"
        out.mkdir()
        args = standalone_check.command(directory, child, 4, mode, "recovery")
        args[0] = sys.executable
        write(child / "command.json", args)
        start = time.monotonic()
        with (child / "native.log").open("x") as f:
            subprocess.run(args, cwd=child, env=env, stdout=f, stderr=subprocess.STDOUT, check=True)
        elapsed = time.monotonic() - start
        groups, calls, stamp = pairs.infer(out, reference[0], "recovery", mode)
        score = pairs.score(calls, groups, reference)
        expected = pairs.lookup("R150_scores", row["seed"], row["condition"], mode)
        if stamp != expected["output_sha256"] or any(
                abs(score[k] - float(expected[k])) > 1e-12 for k in score if k != "calls"):
            raise ValueError("Changed scientific output")
        products = wheel.check_products(child, base / label / mode, mode, 4)
        products["group_file"] = products.pop("groups")
        if products.pop("n_groups") != score["groups"]:
            raise ValueError("Changed group count")
        results.append(dict(case=label, mode=mode, wheel=build["wheel"], commit=build["commit"],
                            inputs=row["input_digest"], wall_s=elapsed, output=stamp,
                            **score, **products))
        print(label, mode, elapsed, score["f1"], flush=True)
    sim.verify(folder, "final")
    path = dest / "replay.tsv"
    table(path, results)
    write(dest / "verified.json", dict(dataset="all", job=os.environ["SLURM_JOB_ID"],
          files={path.name:digest(path)}, original=digest(base / "verified.json"),
          simulation=digest(folder / "verified.json"), script=digest(__file__)))


if __name__ == "__main__":
    run(sys.argv[1])
