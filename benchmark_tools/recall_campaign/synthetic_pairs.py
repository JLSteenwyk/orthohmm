"""Score an independent inference against a regenerated R714 test case."""
import argparse
import csv
from itertools import combinations, product
from pathlib import Path

import simulate_check as sim


RUNS = {"final": ("R149", "R150"), "additional_large": ("R151", "R152")}
ARMS = ("original", "recovery", "orthofinder")


def labels(folder, row):
    path = folder / row["truth_path"]
    truth = sim.read(path)
    if sim.portable_truth(folder, row["seed"], truth) != row["portable_truth"]:
        raise ValueError("Changed truth document")
    owners = {}
    for file in sorted((path.parent / "input").iterdir()):
        for line in file.read_text().splitlines():
            if line.startswith(">"):
                gene = line[1:].split()[0]
                if gene in owners:
                    raise ValueError("Repeated gene ID")
                owners[gene] = file.stem
    positive = {tuple(sorted(p)) for p in truth["ortholog_pairs"]}
    if (len(owners) != int(row["genes"]) or len(positive) != len(truth["ortholog_pairs"]) or
            len(positive) != int(row["positive_pairs"]) or
            any(owners[a] == owners[b] for a, b in positive)):
        raise ValueError("Mismatched label universe")
    return owners, positive, list(truth["families"].values())


def partition(path, owners):
    groups = []
    for line in path.read_text().splitlines():
        name, _, data = line.partition(":")
        if not name or not data.split():
            raise ValueError("Malformed group")
        groups.append(data.split())
    genes = [g for group in groups for g in group]
    if len(genes) != len(owners) or set(genes) != set(owners):
        raise ValueError("Incomplete or repeated gene")
    return groups


def oh_native(path, owners):
    calls = set()
    with path.open() as f:
        records = csv.reader(f, delimiter="\t")
        if next(records) != ["gene_a", "species_a", "gene_b", "species_b"]:
            raise ValueError("Unexpected header")
        for a, ta, b, tb in records:
            pair = tuple(sorted([a, b]))
            if ta == tb or owners[a] != ta or owners[b] != tb or pair in calls:
                raise ValueError("Invalid native pair")
            calls.add(pair)
    return calls


def of_native(root, owners):
    def directional(a, b):
        path = root / ("Orthologues_" + a) / f"{a}__v__{b}.tsv"
        calls = set()
        with path.open() as f:
            records = csv.reader(f, delimiter="\t")
            if next(records) != ["Orthogroup", a, b]:
                raise ValueError("Unexpected table")
            for _, left, right in records:
                for x, y in product(left.split(","), right.split(",")):
                    x, y = x.strip(), y.strip()
                    if owners[x] != a or owners[y] != b:
                        raise ValueError("Unexpected species")
                    calls.add(tuple(sorted([x, y])))
        return calls

    union = set()
    for a, b in combinations(sorted(set(owners.values())), 2):
        forward = directional(a, b)
        if forward != directional(b, a):
            raise ValueError("Asymmetric orthologue tables")
        union.update(forward)
    return union


def infer(out, owners, arm, mode):
    of = arm == "orthofinder"
    if of:
        root, = out.glob("Results_*")
        file = root / "Orthogroups/Orthogroups.txt"
    else:
        file = out / "orthohmm_orthogroups.txt"
    groups = partition(file, owners)
    if mode == "seq":
        calls = {tuple(sorted([a, b])) for group in groups for a, b in combinations(group, 2)
                 if owners[a] != owners[b]}
    elif mode == "phy" and of:
        calls = of_native(root / "Orthologues", owners)
    elif mode == "phy":
        file = out / "orthohmm_phylogeny/orthohmm_pairwise_orthologs.tsv"
        calls = oh_native(file, owners)
    else:
        raise ValueError(mode)
    return groups, calls, None if of else sim.digest(file)


def score(calls, groups, reference):
    owners, positive, families = reference
    tp = len(positive & calls)
    fp = len(calls - positive)
    fn = len(positive - calls)
    founder = {g: i for i, group in enumerate(families) for g in group}
    assignment = {g: i for i, group in enumerate(groups) for g in group}
    if set(founder) != set(owners) or sum(map(len, families)) != len(owners):
        raise ValueError("Inconsistent founders")
    return dict(tp=tp, fp=fp, fn=fn, predicted_pairs=len(calls), precision=tp / len(calls),
                recall=tp / len(positive), f1=2 * tp / (2 * tp + fp + fn),
                coverage=len({g for p in calls for g in p}) / len(owners),
                groups=len(groups), singletons=sum(len(g) == 1 for g in groups),
                fragmented=sum(len({assignment[x] for x in g}) > 1 for g in families),
                merged=sum(len({founder[x] for x in g}) > 1 for g in groups),
                calls=sim.canonical(sorted(calls)))


def lookup(table, seed, condition, mode):
    record, = [r for r in sim.rows(table) if str(seed) == r["seed"] and
               r["condition"] == condition and r["mode"] == mode]
    return record


def standalone(folder, phase, seed, condition, arm, mode, output):
    # Verify the entire regenerated panel before scoring one output.
    row, = [r for r in sim.verify(folder, phase) if r["seed"] == seed and r["condition"] == condition]
    ref = labels(folder, row)
    groups, calls, _ = infer(output, ref[0], arm, mode)
    got = score(calls, groups, ref)
    expected, = [r for r in sim.rows("R716b_counts", phase)
                 if r["seed"] == str(seed) and r["condition"] == condition and
                 r["mode"] == mode and r["arm"] == arm]
    for key, val in got.items():
        print(key, val, "target", expected[key])
    if got["calls"] != expected["calls"]:
        raise SystemExit("Distinct predicted pair set; inspect differences (not necessarily a scoring error)")
    print("Identical cross-species calls")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("phase", choices=RUNS)
    p.add_argument("folder", type=Path)
    p.add_argument("seed", type=int)
    p.add_argument("condition")
    p.add_argument("arm", choices=ARMS)
    p.add_argument("mode", choices=("seq", "phy"))
    p.add_argument("output", type=Path)
    a = p.parse_args()
    standalone(a.folder.resolve(), a.phase, a.seed, a.condition, a.arm, a.mode, a.output)
