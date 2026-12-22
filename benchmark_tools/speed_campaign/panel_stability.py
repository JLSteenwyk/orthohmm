"""Check production predictions against frozen pre-optimization outputs."""
import csv
from itertools import chain
import json
from pathlib import Path
import shutil

from benchmark_tools.audit_ob_orthofinder_provenance import canonical, read_groups
from panel_check import input_ids, partition_hash, validate
from panel_run import check_cli_settings
from profile_cli import digest


def read(path):
    return json.loads(path.read_text())


def seed_partition(work, genes, count):
    """Recover the exact Seq partition before satellite_v2 merges.

    A seed either never merged or appeared as a one-seed endpoint in
    the merge trace. Multiple merges can record the same endpoint.
    """
    families = read_groups(work/"phylogeny_candidate_superfamilies.txt", False)
    with (work/"phylogeny_candidate_seeds.tsv").open() as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))
    canonical(families, genes)
    seen = set()
    seeds = set()
    for i, (row, family) in enumerate(zip(rows, families, strict=True)):
        labels = row["seed_families"].split(",")
        if (row["candidate_family"] != f"Family{i:07d}" or seen.intersection(labels)
                or len(set(labels)) != len(labels)):
            raise ValueError("Invalid seed mapping")
        seen.update(labels)
        if len(labels) == 1:
            seeds.add(tuple(sorted(family)))
    if seen != {f"Seed{i:07d}" for i in range(count)}:
        raise ValueError("Missing baseline seed IDs")
    for merge in read(work/"phylogeny_candidate_merges.json"):
        for end in ("source", "target"):
            if merge[end+"_seed_families"] == 1:
                seeds.add(tuple(sorted(merge[end+"_genes"])))
    if len(seeds) != count:
        raise ValueError("Missing baseline seed memberships")
    partition = canonical(seeds, genes)
    owner = {gene: i for i, group in enumerate(partition) for gene in group}
    for family, row in zip(families, rows):
        components = {owner[g] for g in family}
        if (len(components) != len(row["seed_families"].split(","))
                or sorted(chain.from_iterable(partition[i] for i in components)) != sorted(family)):
            raise ValueError("Seed memberships disagree with candidate families")
    return partition_hash(partition)


def common_files(root):
    work = root/"out/orthohmm_working_res"
    files = ["gene_names.txt", "gene_to_species.npy", "hit_queries.npy", "hit_targets.npy", "hit_scores.npy"]
    return dict(edges=digest(work/"orthohmm_edges.txt"),
                **{key: digest(work/"high_sensitivity_checkpoint"/key) for key in files})


def reference(root, expected, build, method):
    manifest = read(root/"manifest.json")
    if manifest["code"] != build or manifest["inputs"] != expected or any(
            digest(root/"input"/name) != checksum for name, checksum in expected.items()):
        raise ValueError(f"Different baseline software or inputs: {root}")
    # The old diagnostic manifests lack a tools map. Check the recorded
    # tool paths against both the tree manifest and this panel's PATH.
    tools = {shutil.which(name) for name in ("mafft", "FastTree")}
    check_cli_settings(root, dict(manifest, method=method, tools=tools), 32)
    evidence = validate(root, method)
    evidence.pop("stages_wall_s")
    return dict(evidence, **common_files(root))


def baseline(directory, inputs, build):
    matches = {}
    for size, expected in inputs.items():
        root = directory/f"base-{size}-phy-nohp"
        phy = reference(root, expected, build, "base-phy")
        count = read(root/"metrics.json")["counts"]["phylogeny_seed_families"]
        partition = seed_partition(root/"out/orthohmm_working_res", input_ids(root/"input"), count)
        seq = dict(genes=phy["genes"], groups=count, partition=partition, **common_files(root))
        if size == "4":
            direct = reference(directory/"base-4-seq-raw", expected, build, "base-seq")
            if any(direct[key] != value for key, value in seq.items()):
                raise ValueError("Reconstructed seeds disagree with archived sequence inference")
            seq = direct
        matches[size] = {"new-seq": seq, "new-phy": phy}
    return matches


def differences(references, row, folder):
    expected = references[str(row["size"])][row["method"]]
    actual = dict(read(folder/"validation.json"), **common_files(folder))
    return sorted(key for key, value in expected.items() if actual[key] != value)
