"""Run a fresh marker-protected CLI on previously scored development cases."""
import argparse
import json
from pathlib import Path
import shutil
import sys

from audit_policies import command_for, failure, oh_check, read, score, validate_case
from protected_cli import MARKER, GENE
from simulation_policies import (CONDITIONS, PANEL, PANELS, PROTOCOL, POLICIES, UPSTREAM,
                                 WRAPPER, cases, digest, execute, files_in, pin_cores,
                                 prepare, save, transformed)

DRIVER = Path(__file__).with_name("protected_cli.py").resolve()
TREE = "out/orthohmm_phylogeny"


def source_runs(paths, build, rows, terminal):
    runs = {}
    for path in paths:
        manifest = read(path/"manifest.json")
        if (manifest["candidate"] != build or manifest["policies"] != POLICIES
                or manifest["perturbation"] != (PROTOCOL if terminal else None)
                or manifest["panel"] != PANELS[PANEL]["sha256"]
                or digest(WRAPPER) != manifest["wrapper"]
                or digest(WRAPPER.with_name("alignment_screen.py")) != manifest["screen"]
                or any(digest(Path(p)) != sha for p,sha in manifest["tools"].items())):
            raise ValueError("Control simulation environment changed")
        for index in manifest["indices"]:
            if index in runs or index not in range(len(rows)):
                raise ValueError("Duplicate or invalid index")
            runs[index] = path, manifest
    if len(runs) != len(rows):
        raise ValueError("Incomplete development panel")
    return runs


def verify_policy(trial, originals, mafft):
    trees = trial/TREE
    reference, genes = originals/"exact"/TREE, originals/"retree_two"/TREE
    expected = {}
    for role, rel, old, flags in (
            (GENE, Path("."), genes, ["--retree", "2", "--maxiterate", "2"]),
            (MARKER, Path("species_tree_inference"), reference, ["--auto"])):
        for name in ("candidate_fastas", "alignments"):
            for path in (trees/rel/name).glob("*.faa"):
                if digest(path) != digest(old/rel/name/path.name):
                    raise ValueError("Different family input or alignment: "+str(path))
                if name == "candidate_fastas":
                    expected[str(path)] = (role, [mafft, "--thread", "1", *flags, "--anysymbol", str(path)])
    log = trial/"out/protected.jsonl"
    for line in log.read_text().splitlines():
        row = json.loads(line)
        cmd = row["command"]
        if expected.pop(cmd[-1], None) != (row["role"], cmd):
            raise ValueError("Incorrect or repeated command")
    if expected:
        raise ValueError("Missing alignment command")
    for name in ("species_tree.rooted.nwk", "species_tree_inference/species_tree_alignment.faa",
                 "species_tree_inference/species_tree.raw.nwk"):
        if digest(trees/name) != digest(reference/name):
            raise ValueError("Changed marker matrix or species tree")
    for path in (trees/"gene_trees").glob("*.raw.nwk"):
        if digest(path) != digest(genes/"gene_trees"/path.name):
            raise ValueError("Changed raw gene tree")
    return digest(log)


def check(run, folder, prepared, original, result, tools):
    _, truth, records, owners, species = prepared
    cmd = command_for("new-phy", run, sys.executable, "mafft")
    cmd[cmd.index("-c")+1] = "4"
    cmd[1:3] = [str(DRIVER)]
    if (cmd != read(run/"command.json") or result["status"] != original["arms"]["exact"]["status"]
            or {p.name:digest(p) for p in (run/"input").iterdir()} != {
                Path(r["absolute_path"]).name:r["sha256"] for r in records}):
        raise ValueError("Wrong command, input or completion")
    work = run/"out/orthohmm_working_res"
    upstream = {k:digest(work/k) for k in UPSTREAM}
    if any(original["evidence"]["exact"][k] != sha for k,sha in upstream.items()):
        raise ValueError("Different graph or candidates")
    log = run/"out/protected.jsonl"
    if result["status"] != "complete":
        if result != failure(1, (run/"native.log").read_text()) or log.stat().st_size:
            raise ValueError("Unexpected failure")
    else:
        checks = oh_check(run, True, set(owners))
        checks.pop("stages_wall_s")
        checks.update({k:v for k,v in upstream.items() if k != "phylogeny_candidate_seeds.tsv"})
        if (checks != result["checks"] or score(run/"out", truth, owners, species) != result["score"]):
            raise ValueError("Outcome did not reproduce")
        mafft, = [p for p in tools if Path(p).name == "mafft"]
        verify_policy(run, folder, mafft)
    return dict(upstream=upstream, result=result, commands=digest(log),
                controls={k:original["arms"][k] for k in ("exact", "retree_two")})


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for key in ("archive", "previous", "candidate", "dest"):
        p.add_argument(key, type=Path)
    p.add_argument("screens", nargs="+", type=Path)
    p.add_argument("--terminal-indels", action="store_true")
    p.add_argument("--indices", type=int, nargs="+")
    p.add_argument("--read", action="store_true")
    args = p.parse_args()
    root, previous, dest = (x.resolve() for x in (args.archive, args.previous, args.dest))
    terminal = args.terminal_indels
    rows = cases(root)
    if terminal:
        rows = rows[:2*len(CONDITIONS)]
    indices = args.indices or list(range(len(rows)))
    build = files_in(args.candidate.resolve()/"orthohmm")
    runs = source_runs([s.resolve() for s in args.screens], build, rows, terminal)
    if len(indices) != len(set(indices)) or not set(indices) <= set(runs):
        raise ValueError("Invalid index selection")
    tools = {str(x): digest(Path(x)) for x in (shutil.which("mafft"), shutil.which("FastTree"))}
    meta = dict(indices=indices, terminal=terminal, build=build, tools=tools,
                driver=digest(DRIVER), screen=digest(Path(__file__)))
    pin_cores(1 if args.read else 4)
    if not args.read:
        dest.mkdir()
        save(dest/"manifest.json", meta)
    if read(dest/"manifest.json") != meta:
        raise ValueError("Source changed")
    for i in indices:
        old, manifest = runs[i]
        if not tools.items() <= manifest["tools"].items():
            raise ValueError("Changed executables")
        row = rows[i]
        original = validate_case(old, root, previous, i, row, terminal, manifest)
        prepared = prepare(root, row)
        name = prepared[0]
        if terminal:
            prepared = transformed(prepared, row["seed"], previous/name/"perturbed", verify=True)
        folder = dest/name
        path = folder/"checked.json"
        if args.read:
            result = read(path)["result"]
        else:
            folder.mkdir()
            result = execute("protected", folder, prepared, args, policy_command=[str(DRIVER)])
        verified = check(folder/"protected", old/name, prepared, original, result, tools)
        verified.update(index=i, case=name, condition=row["condition"], truth=row["truth_sha256"])
        if not args.read:
            save(path, verified)
        if read(path) != verified:
            raise ValueError("Receipt changed: "+name)
        print(i, name, result["status"], flush=True)


if __name__ == "__main__":
    main()
