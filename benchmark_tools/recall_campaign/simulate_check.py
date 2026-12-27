"""Regenerate evaluated (never reserve) cases and verify their labels off-site."""
import argparse
import csv
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
import os
from pathlib import Path
from unittest.mock import patch

import reserve_panel as recipe
from reserve_panel import HERE, digest, read


PHASES = {"final": (40, 70), "additional_large": (10, 10)}
FREEZE = "912df5cb4d4bf34f69f21016811f998a4ee51a1a4e03629fa8c0c4539b4de204"


def rows(name, phase=None):
    with (HERE / (name + ".tsv")).open() as f:
        return [r for r in csv.DictReader(f, delimiter="\t") if not phase or r["phase"] == phase]


def canonical(data):
    return hashlib.sha256(json.dumps(data, sort_keys=True, separators=(",", ":")).encode()).hexdigest()


def check(path, item):
    if path.stat().st_size != item["bytes"] or digest(path) != item["sha256"]:
        raise ValueError(("Changed file", path))


def portable_truth(folder, seed, truth):
    if "family_length_assignment" in truth:
        location = truth["family_length_assignment"]
        actual = folder / "family_lengths" / (str(seed) + ".json")
        if location["absolute_path"] != str(actual) or location["path"] != actual.name:
            raise ValueError("Unexpected length assignment")
        check(actual, location)
        # All other keys and the ordering of every JSON array remain significant.
        relative = dict(location, absolute_path=actual.relative_to(folder).as_posix())
        truth = dict(truth, family_length_assignment=relative)
    return canonical(truth)


def case(folder, phase, item, design):
    path, inputs = Path(item["truth"]), Path(item["input"])
    if inputs != path.parent / "input":
        raise ValueError("Unexpected input location")
    truth = read(path)
    files = truth.get("prepared_inputs", truth["inputs"])
    evidence = []
    for entry in files:
        p = path.parent / entry["path"]
        if p.parent != inputs or p.suffix != ".fasta":
            raise ValueError("Unexpected sequence path")
        check(p, entry)
        evidence.append((p.name, entry["sha256"]))
    if sorted(p.name for p in inputs.iterdir()) != sorted(n for n, _ in evidence):
        raise ValueError("Changed set of proteomes")
    row = dict(phase=phase, seed=item["seed"], condition=item["condition"],
               proteomes=len(files), families=len(truth["families"]), genes=truth["extant_genes"],
               positive_pairs=len(truth["ortholog_pairs"]), input_digest=canonical(sorted(evidence)))
    if any(str(value) != design[key] for key, value in row.items()):
        raise ValueError(("Inconsistent input", row))
    return dict(**row, parent=item["parent"], truth_path=path.relative_to(folder).as_posix(),
                portable_truth=portable_truth(folder, item["seed"], truth))


def selection(folder, phase):
    data = read(folder / "manifest.json")
    freeze = HERE / "R138_frozen.json"
    proof = data["confirmation"]
    if (proof["stage"] != phase or proof["source"] != digest(recipe.__file__) or
            proof["freeze"] != FREEZE or digest(freeze) != FREEZE):
        raise ValueError("Changed recipe or freeze")
    labels = [r["label"] for r in data["simulation_runs"] if recipe.selected(phase, r)]
    cases = [r for r in data["datasets"] if recipe.selected(phase, r)]
    design = rows("confirmation_design", phase)
    index = {(int(r["seed"]), r["condition"]): r for r in design}
    if ((len(labels), len(cases)) != PHASES[phase] or len(design) != len(cases) or
            len(index) != len(design) or len(labels) != len(set(labels)) or
            {r["parent"] for r in cases} != set(labels) or
            {(r["seed"], r["condition"]) for r in cases} != set(index)):
        raise ValueError("Changed test roster")
    return labels, [(r, index[r["seed"], r["condition"]]) for r in cases]


def generate(source, folder, phase, workers):
    if source.name != "Zombi_publication_candidate" or not (source / ".git").exists():
        raise ValueError("Expected pinned Zombi_publication_candidate checkout")
    available = len(os.sched_getaffinity(0)) if hasattr(os, "sched_getaffinity") else os.cpu_count()
    if not 1 <= workers <= min(available, int(os.getenv("SLURM_CPUS_PER_TASK", available))):
        raise ValueError("Worker count exceeds local allocation")
    with patch.object(recipe, "WORK", source.parent):
        sha = recipe.materialize(phase, folder, HERE / "R138_frozen.json")
    labels, _ = selection(folder, phase)
    with ThreadPoolExecutor(max_workers=workers) as pool:
        return list(pool.map(lambda s: recipe.generate_one(folder, folder / "manifest.json", sha, s), labels))


def verify(folder, phase):
    _, cases = selection(folder, phase)
    result = [case(folder, phase, item, design) for item, design in cases]
    if [{key: str(v) for key, v in r.items()} for r in result] != rows("R714_cases", phase):
        raise ValueError("Regenerated labels or inputs differ from frozen targets")
    return result


def run(folder, phase, source=None, workers=1):
    statuses = generate(source, folder, phase, workers) if source else None
    result = verify(folder, phase)
    if source:
        out = folder / "cases.tsv"
        with out.open("x", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=list(result[0]), delimiter="\t", lineterminator="\n")
            writer.writeheader()
            writer.writerows(result)
        proof = dict(dataset=phase, manifest=digest(folder / "manifest.json"), generation=statuses,
                     job=os.getenv("SLURM_JOB_ID", "local"), files={out.name: digest(out)},
                     verifier=digest(__file__), targets=digest(HERE / "R714_cases.tsv"))
        with (folder / "verified.json").open("x") as f:
            json.dump(proof, f, indent=2, sort_keys=True)
    print(phase, "verified", len(result), "cases,", sum(r["proteomes"] for r in result), "proteomes")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("phase", choices=PHASES)
    p.add_argument("folder", type=Path)
    p.add_argument("--generate", type=Path, metavar="ZOMBI_CHECKOUT")
    p.add_argument("--workers", type=int, default=1)
    a = p.parse_args()
    run(a.folder.resolve(), a.phase, a.generate.resolve() if a.generate else None, a.workers)
