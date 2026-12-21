"""Compare fresh protected-marker profiles, including raw scores and family inputs."""
import argparse
import json
from pathlib import Path

from audit_canonical_qfo import TREE, WORK, PREDICTION, CANDIDATES, group_check
from audit_transfer import compare_settings, inventory
from canonical_alignment import (assessment, check_trial, compare_pairs, differences, digest,
                                 gene_species, inputs, inspect, matched_search, phy, read,
                                 score_orthobench, validate)
from profile_protected import identity
from protected_markers import marker_hashes
from sample_search import qfo_inputs


def commands(run, mafft, files):
    trees = run/"out"/TREE
    pending = {}
    for name in files:
        path = trees/name
        marker = name.startswith("species_tree_inference/")
        flags = ["--auto"] if marker else ["--retree", "2", "--maxiterate", "2"]
        role = "species-tree family alignment" if marker else "alignment"
        pending[str(path)] = dict(role=role,
            command=[mafft, "--thread", "1", *flags, "--anysymbol", str(path)])
    log = run/"out/protected.jsonl"
    with log.open() as stream:
        for line in stream:
            row = json.loads(line)
            if pending.pop(row["command"][-1], None) != row:
                raise ValueError("Unexpected or duplicated alignment")
    if not files or pending:
        raise ValueError("Missing alignments")
    return digest(log)


def settings(run, meta):
    flags = [f.replace(str(run), "ROOT") for f in meta["flags"]]
    cpus = meta["cpus"]
    if (not meta["code"] or not meta["inputs"] or not meta["python"]
            or len(set(cpus)) != len(cpus) or flags.count("-c") != 1
            or str(len(cpus)) != flags[flags.index("-c")+1]):
        raise ValueError("Missing source or CPU settings")
    return (meta["code"], meta["inputs"], meta["python"], meta["trial"]["tools"], flags)


def evaluate(archive, control, protected, retree=None):
    runs = [control.resolve(), protected.resolve()]
    if retree:
        runs.append(retree.resolve())
    metas = [read(run/"manifest.json") for run in runs]
    spec = [settings(run, meta) for run, meta in zip(runs, metas)]
    if len(set(runs)) != len(runs) or any(s != spec[0] for s in spec[1:]):
        raise ValueError("Different builds, inputs, tools, flags or duplicate run")
    check_trial(runs[0], metas[0], "exact")
    if metas[1]["trial"] != identity():
        raise ValueError("Unverified protected alignment implementation")
    if retree:
        check_trial(runs[2], metas[2], "retree_two")
    for i, run in enumerate(runs):
        if (run/"out/protected.jsonl").exists() != (i == 1):
            raise ValueError("Unexpected protected alignment log")
    size = len(metas[0]["inputs"])
    source, hashes = qfo_inputs(archive) if size == 78 else inputs(archive, size)
    if hashes != metas[0]["inputs"]:
        raise ValueError("Wrong reference input set")
    base = inspect(runs[0])
    for run in runs[1:]:
        matched_search(base, inspect(run))
    species = gene_species(source, list(hashes))
    taxa = set(species.values())
    trees = [r/"out"/TREE for r in runs]
    work = [r/"out"/WORK for r in runs]
    candidates = {f"Family{i:07d}": members for i,members in
                  enumerate(phy._read_clusters(work[0]/CANDIDATES))}
    checks = [validate(r, "new-phy") for r in runs]
    records, alignments, families = [], [], []
    for t,w,check in zip(trees,work,checks):
        record, _, aligned, counts = inventory(t, candidates, taxa)
        if (record["input_cluster_sha256"] != digest(w/CANDIDATES)
                or {p["filename"]:p["sha256"] for p in record["input_proteomes"]} != hashes
                or group_check(w/PREDICTION, species) != check["partition"]):
            raise ValueError("Unverified phylogeny inputs or partition")
        if records:
            compare_settings(records[0], record)
        records.append(record)
        alignments.append(aligned)
        families.append(counts)
    if marker_hashes(trees[0], records[0], taxa) != marker_hashes(trees[1], records[1], taxa):
        raise ValueError("Marker inputs, alignments, matrix or tree differ")
    mafft, = [p for p in metas[1]["trial"]["tools"] if Path(p).name == "mafft"]
    report = dict(proteomes=size, checks=checks, inventories=families,
                  candidates=sum(r["count"] for r in base["pairs"]),
                  hits=sum(r["kept"] for r in base["pairs"]),
                  commands=commands(runs[1], mafft, alignments[1]),
                  changed=differences(*alignments[:2]),
                  versus_auto=compare_pairs(*trees[:2], species))
    if retree:
        delta = differences(*alignments[1:])
        if delta["genes"] or any(digest(p) != digest(trees[2]/"gene_trees"/p.name)
                for p in (trees[1]/"gene_trees").glob("*.raw.nwk")):
            raise ValueError("Different gene alignment or raw tree")
        report.update(versus_retree=compare_pairs(trees[2], trees[1], species))
    if size == 12:
        a,b = [score_orthobench(archive, w/PREDICTION) for w in work[:2]]
        if a["references"] != b["references"] or a["details"]["refogs"] != 70:
            raise ValueError("Reference groups changed")
        report.update(orthobench=assessment(a["details"], b["details"]))
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("archive", "control", "protected"):
        parser.add_argument(key, type=Path)
    parser.add_argument("--retree", type=Path)
    print(json.dumps(evaluate(**vars(parser.parse_args())), indent=2, allow_nan=False))
