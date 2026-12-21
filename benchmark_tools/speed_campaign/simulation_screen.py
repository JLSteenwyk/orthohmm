"""Fresh CLI accuracy checks on development simulations, never primary timing."""
import argparse
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys

from benchmark_tools.assemble_simulation_results import input_universe
from benchmark_tools.reproduce_simulation_panels import PANELS, CONDITIONS, checked_records
from benchmark_tools.simulation_conditions import score_pairs
from benchmark_tools.simulation_method_outputs import load_predictions
from panel_check import oh_check
from panel_run import command_for, files_in, save
from profile_cli import digest, pin_cores
from terminal_stress import PROTOCOL, transformed

PANEL = "variable_length_v2"
METHOD = "orthohmm_satellite_v2"
SEQUENCE_METHOD = "orthohmm_high_sensitivity"
ARMS = ("original", "exact", "famsa")
FAILURE = "Cannot infer a species tree because no connected multi-species single-copy families"


def cases(root, method=METHOD):
    file = root / "benchmark_tools/results/simulation_variable_native_results_20260916.json"
    if digest(file) != PANELS[PANEL]["sha256"]:
        raise ValueError("Development panel changed")
    controls, rows, _ = checked_records(json.loads(file.read_text()))
    return [rows[condition, seed, method] for seed in controls["seeds"] for condition in CONDITIONS]


def prepare(root, row):
    name = f"{row['condition']}_{row['seed']}"
    panel = root / "benchmarks/work/publication_variable_simulation_panel_v2"
    if row["condition"] in ("missing20", "uneven_taxa", "taxon_count_control"):
        folder = panel/"derived"/str(row["seed"])/row["condition"]
    else:
        folder = panel/"prepared"/name
    truth_file = folder/"truth.json"
    if digest(truth_file) != row["truth_sha256"]:
        raise ValueError("Truth changed")
    truth = json.loads(truth_file.read_text())
    inputs = truth["prepared_inputs"] if "prepared_inputs" in truth else truth["inputs"]
    records = [dict(item, absolute_path=str(folder/item["path"])) for item in inputs]
    owners, species = input_universe(records, truth)
    if {Path(r["absolute_path"]) for r in records} != set((folder/"input").iterdir()):
        raise ValueError("Unexpected input directory contents")
    return name, truth, records, owners, species


def score(output, truth, owners, species, method=METHOD):
    pairs, _ = load_predictions(method, output, owners, species)
    result = score_pairs(pairs, truth["ortholog_pairs"], owners)
    if result["duplicate_prediction_rows"] or result["undefined_ratios"]:
        raise ValueError("Duplicate or undefined predictions")
    return result


def failure(status, log):
    # stdout can flush after the Python traceback in a redirected process.
    errors = [line for line in log.splitlines() if "Error:" in line]
    prefix = "orthohmm.phylogeny.PhylogenyConfigurationError: " + FAILURE
    if status == 1 and len(errors) == 1 and errors[0].startswith(prefix):
        return dict(status="no_connected_markers", reason=errors[0])
    raise RuntimeError(f"Unexpected process exit {status}: {log[-400:]}")


def execute(arm, folder, prepared, args, *, policy_command=None):
    _, truth, records, owners, species = prepared
    dest = folder/arm
    dest.mkdir()
    for d in ("input", "out"):
        (dest/d).mkdir()
    for item in records:
        source = Path(item["absolute_path"])
        target = dest/"input"/source.name
        shutil.copyfile(source, target)
        if digest(target) != item["sha256"]:
            raise ValueError("Copied input differs")
    build = args.baseline if arm == "original" else args.candidate
    env = {**os.environ, "PYTHONPATH": str(build.resolve()), "CUDA_VISIBLE_DEVICES": "",
           "PYTHONHASHSEED": "0", "OMP_NUM_THREADS": "4", "OPENBLAS_NUM_THREADS": "1",
           "MKL_NUM_THREADS": "1", "NUMBA_NUM_THREADS": "4", "NUMPY_MADVISE_HUGEPAGE": "0"}
    aligner = str(args.famsa.resolve()) if arm == "famsa" else "mafft"
    cmd = command_for("new-phy", dest, sys.executable, aligner)
    cmd[cmd.index("-c")+1] = "4"
    if policy_command:
        cmd[1:3] = policy_command
    save(dest/"command.json", cmd)
    with (dest/"native.log").open("x") as log:
        run = subprocess.run(cmd, env=env, cwd=dest, stdout=log, stderr=subprocess.STDOUT)
    if run.returncode:
        return failure(run.returncode, (dest/"native.log").read_text())
    validated = oh_check(dest, True, set(owners))
    work = dest/"out/orthohmm_working_res"
    validated.pop("stages_wall_s")
    for fname in ("phylogeny_candidate_superfamilies.txt", "phylogeny_candidate_merges.json",
                  "orthohmm_edges.txt"):
        validated[fname] = digest(work/fname)
    return dict(status="complete", checks=validated, score=score(dest/"out", truth, owners, species))


def check_arms(arms):
    original, exact, changed = (arms[k] for k in ARMS)
    if original != exact:
        raise ValueError("Exact candidate changed outputs")
    if original["status"] != changed["status"]:
        raise ValueError("Different completion status")
    if changed["status"] == "complete":
        for key in ("phylogeny_candidate_superfamilies.txt", "phylogeny_candidate_merges.json",
                    "orthohmm_edges.txt"):
            if original["checks"][key] != changed["checks"][key]:
                raise ValueError("Upstream predictions differ across aligners")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for key in ("archive", "baseline", "candidate", "famsa", "dest"):
        p.add_argument(key, type=Path)
    p.add_argument("--indices", nargs="+", type=int)
    p.add_argument("--terminal-indels", action="store_true")
    args = p.parse_args()
    root = args.archive.resolve()
    cpus = pin_cores(4)
    rows = cases(root)
    if args.terminal_indels:
        rows = rows[:2*len(CONDITIONS)]
    indices = args.indices or list(range(len(rows)))
    if len(set(indices)) != len(indices) or not set(indices) <= set(range(len(rows))):
        raise ValueError("Invalid development indices")
    dest = args.dest.resolve()
    dest.mkdir()
    save(dest/"manifest.json", dict(cpus=cpus, indices=indices, panel=PANELS[PANEL]["sha256"],
        perturbation=PROTOCOL if args.terminal_indels else None,
        original=files_in(args.baseline/"orthohmm"), candidate=files_in(args.candidate/"orthohmm"),
        tools={str(tool): digest(Path(tool)) for tool in
               (shutil.which("mafft"), shutil.which("FastTree"), args.famsa.resolve())}))
    for index in indices:
        row = rows[index]
        prepared = prepare(root, row)
        folder = dest/prepared[0]
        folder.mkdir()
        if args.terminal_indels:
            prepared = transformed(prepared, row["seed"], folder/"perturbed")
        results = {}
        for j in range(len(ARMS)):
            arm = ARMS[(index+j) % len(ARMS)]
            results[arm] = execute(arm, folder, prepared, args)
            save(folder/arm/"result.json", results[arm])
            print(index, prepared[0], arm, results[arm]["status"], flush=True)
        check_arms(results)
        save(folder/"checked.json", dict(index=index, condition=row["condition"], seed=row["seed"],
             truth=row["truth_sha256"], archived_status=row["status"], arms=results))


if __name__ == "__main__":
    main()
