"""Compare fresh development-only CLI arms to the audited MAFFT control."""
import argparse
import json
from pathlib import Path
import shutil

from alignment_screen import ALTERNATIVES, FAST_MAFFT, RETREE_TWO
from simulation_audit import read_case
from simulation_screen import (CONDITIONS, PANEL, PANELS, PROTOCOL, cases, digest, execute,
                               files_in, pin_cores, prepare, save, transformed)

POLICIES = {"fast_mafft": FAST_MAFFT, "retree_two": RETREE_TWO, "kalign": ALTERNATIVES["kalign"]}
METHODS = ("exact", *POLICIES)
WRAPPER = Path(__file__).resolve().with_name("simulation_policy_cli.py")
UPSTREAM = ("phylogeny_candidate_superfamilies.txt", "phylogeny_candidate_merges.json",
            "phylogeny_candidate_seeds.tsv", "orthohmm_edges.txt")


def evidence(run, arm):
    work = run/"out/orthohmm_working_res"
    result = {k: digest(work/k) for k in UPSTREAM}
    if arm != "exact":
        plan = run/"out/policy.json"
        if json.loads(plan.read_text())["policy"] != POLICIES[arm]:
            raise ValueError("Alignment policy mismatch")
        result.update(policy=digest(plan), commands=digest(run/"out/commands.jsonl"))
    return result


def check(results, records, reference):
    if set(results) != set(METHODS) or set(records) != set(METHODS):
        raise ValueError("Incomplete policy comparison")
    if results["exact"] != reference:
        raise ValueError("Different reference outcome")
    for arm in METHODS:
        if reference["status"] != results[arm]["status"]:
            raise ValueError("Different completion status")
        if any(records[arm][key] != records["exact"][key] for key in UPSTREAM):
            raise ValueError("Upstream files changed")


def reference(root, row, index, archived, terminal):
    prepared = prepare(root, row)
    previous = archived/prepared[0]
    if terminal:
        prepared = transformed(prepared, row["seed"], previous/"perturbed", verify=True)
    case = read_case(previous, index, row, prepared, legacy=not terminal)
    return case["arms"]["original"], prepared


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for key in ("archive", "previous", "candidate", "kalign", "dest"):
        p.add_argument(key, type=Path)
    p.add_argument("--terminal-indels", action="store_true")
    p.add_argument("--indices", type=int, nargs="+")
    args = p.parse_args()
    root = args.archive.resolve()
    rows = cases(root)
    if args.terminal_indels:
        rows = rows[:2*len(CONDITIONS)]
    indices = args.indices or list(range(len(rows)))
    if len(set(indices)) != len(indices) or not set(indices) <= set(range(len(rows))):
        raise ValueError("Invalid development indices")
    cpus = pin_cores(4)
    kalign = args.kalign.resolve(strict=True)
    dest = args.dest.resolve()
    dest.mkdir()
    save(dest/"manifest.json", dict(cpus=cpus, indices=indices, panel=PANELS[PANEL]["sha256"],
         perturbation=PROTOCOL if args.terminal_indels else None, policies=POLICIES,
         wrapper=digest(WRAPPER), screen=digest(WRAPPER.with_name("alignment_screen.py")),
         candidate=files_in(args.candidate/"orthohmm"),
         tools={str(t): digest(Path(t)) for t in (shutil.which("mafft"), shutil.which("FastTree"), kalign)}))
    for i in indices:
        row = rows[i]
        baseline, prepared = reference(root, row, i, args.previous, args.terminal_indels)
        folder = dest/prepared[0]
        folder.mkdir()
        results, records = {}, {}
        for j in range(len(METHODS)):
            arm = METHODS[(i+j) % len(METHODS)]
            command = None if arm == "exact" else [str(WRAPPER), arm, str(kalign)]
            results[arm] = execute(arm, folder, prepared, args, policy_command=command)
            records[arm] = evidence(folder/arm, arm)
            save(folder/arm/"result.json", results[arm])
            print(i, prepared[0], arm, results[arm]["status"], flush=True)
        check(results, records, baseline)
        save(folder/"checked.json", dict(index=i, condition=row["condition"], seed=row["seed"],
             truth=row["truth_sha256"], archived_status=row["status"], arms=results,
             evidence=records))


if __name__ == "__main__":
    main()
