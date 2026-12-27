"""R726: test a user's pip installation with the regenerated, not archived, inputs."""
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path
from time import monotonic

import wheel_replay as wheel
import reader_env
import simulate_check as sim
import standalone_check
import synthetic_pairs as pairs
from common import HERE, REC, digest, read, task_cpus, write
from report import table
from wheel_build import inventory, release, runtime


APP = REC / "results/R724-all"
CASES = (("final", 73261201, "divergent"),
         ("final", 73261201, "turnover"),
         ("additional_large", 73261301, "turnover"),
         ("final", 73261205, "divergent_turnover"))
APP_DRIVER = "7562f48599392e18862da451a96109cf17e3e7416eaabff8ef81c85a3d7199a1"


def environment(dest):
    proof = APP / "verified.json"
    cfg = read(proof)
    audit = cfg["audit"]
    row, = sim.rows("R724_jobs")
    if (digest(proof) != row["sha256"] or audit["commit"] != release()["app"]
            or cfg["driver"] != APP_DRIVER or audit["probe"] != digest(APP / "probe.json")
            or audit["leiden"] == release()["leiden"]
            or any(digest(APP / name) != sha for name, sha in cfg["files"].items())):
        raise ValueError("Different installation or not a distinct Leiden extension")
    base = APP / "venv"
    exe = str(base / "bin/python")
    env = reader_env.isolated(dest, 4)
    env.update(PATH=str(base / "bin") + os.pathsep + runtime()["spec"]["path"], NUMPY_MADVISE_HUGEPAGE="0")
    pin = runtime()["identity"]["files"]
    for tool in ("mafft", "FastTree"):
        path = shutil.which(tool, path=env["PATH"])
        if not path or pin[path] != digest(path):
            raise ValueError("External program changed")
    expected = read(APP / "probe.json")
    probe = json.loads(subprocess.check_output([exe,"-c",reader_env.PROBE],env=env,cwd=dest))
    root = Path(probe["module"]).parent
    if (probe != expected["observed"] or inventory(root) != expected["installed"]
            or not root.is_relative_to(base) or digest(probe["leiden"]) != audit["leiden"]):
        raise ValueError("Unexpected stock application")
    packages = json.loads(subprocess.check_output([exe,"-c",reader_env.RUNTIME],env=env,cwd=dest))
    if packages != {r["package"]:r["version"] for r in sim.rows("R724_inventory")}:
        raise ValueError("Changed package versions")
    return exe, env, audit


def evaluate(dest, entry, mode, src, ref, expected, setup):
    child = dest / f"{entry['condition']}_{entry['seed']}" / mode
    out = child / "out"
    out.mkdir(parents=True)
    args = standalone_check.command(src, child, 4, mode, "recovery")
    exe, env, audit = setup
    args[0] = exe
    write(child / "command.json", args)
    start = monotonic()
    with (child / "native.log").open("x") as f:
        subprocess.run(args, cwd=child, env=env, stdout=f, stderr=subprocess.STDOUT, check=True)
    elapsed = monotonic() - start
    groups, calls, stamp = pairs.infer(out, ref[0], "recovery", mode)
    score = pairs.score(calls, groups, ref)
    run = pairs.RUNS[entry["phase"]][1]
    target = pairs.lookup(run + "_scores",entry["seed"],entry["condition"],mode)
    orig, = [p for p in (REC / "results").glob(run+"p*-" + entry["phase"])
             if (p / child.parent.name).is_dir()]
    if digest(orig / child.parent.name / mode / "command.json") == digest(child / "command.json"):
        raise ValueError("Not a new execution")
    status = "exact"
    try:
        products = wheel.check_products(child, orig / child.parent.name / mode, mode, 4)
        if (stamp != target["output_sha256"] or products["n_groups"] != score["groups"]
                or products["groups"] != digest(out / "orthohmm_orthogroups.txt")
                or score["calls"] != expected["calls"]
                or any(abs(score[k] - float(target[k])) > 1e-12 for k in score if k != "calls")):
            raise ValueError("Different counts or files")
        write(child / "comparison.json", products)
    except ValueError as err:
        status = "different"
        write(child / "comparison.json", dict(message=str(err)))
    print(child.parent.name, mode, elapsed, status, flush=True)
    return dict(case=child.parent.name, mode=mode, reference=run, status=status, stock=audit["leiden"],
                release=audit["commit"], wall_s=elapsed, output=stamp, inputs=entry["input_digest"],
                compare=digest(child / "comparison.json"), expected_calls=expected["calls"], **score)


def run(name):
    if task_cpus() != 4:
        raise ValueError("Expected four cores")
    dest = REC / "results" / name
    dest.mkdir()
    setup = environment(dest)
    panels = {phase:REC / "results" / ("R725-" + phase) for phase in pairs.RUNS}
    inputs = {phase:sim.verify(p,phase) for phase,p in panels.items()}
    output = []
    for phase, seed, condition in CASES:
        case, = [r for r in inputs[phase] if r["seed"] == seed and r["condition"] == condition]
        folder = panels[phase]
        src = (folder / case["truth_path"]).parent / "input"
        ref = pairs.labels(folder, case)
        for mode in ("seq", "phy"):
            expected, = [r for r in sim.rows("R716b_counts",phase) if r["arm"]=="recovery" and
                         r["mode"]==mode and r["seed"]==str(seed) and r["condition"]==condition]
            output.append(evaluate(dest, case, mode, src, ref, expected, setup))
    table(dest / "replay.tsv", output)
    if any(r["status"] != "exact" for r in output):
        raise ValueError("Stock CLI disagreement; inspect preserved predictions")
    for phase, p in panels.items():
        sim.verify(p, phase)
    write(dest / "verified.json", dict(job=os.environ["SLURM_JOB_ID"], dataset="all",
          driver=digest(__file__), installation=digest(APP / "verified.json"),
          simulations={phase:digest(p / "verified.json") for phase,p in panels.items()},
          files={"replay.tsv":digest(dest / "replay.tsv")}))


if __name__ == "__main__":
    run(sys.argv[1])
