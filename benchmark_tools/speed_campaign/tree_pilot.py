"""Screen tree settings with identical archived alignments, not benchmark truth."""
import argparse
import itertools
import json
import os
from pathlib import Path
import shutil

from alignment_pilot import sample, validate, run
from evaluate_replay import topology
from profile_cli import digest, pin_cores
from replay_orthobench import check_source
from orthohmm import phylogeny_pipeline as phy


SETTINGS = {"reference": [], "replicates": ["-boot", "250"],
            "rounds": ["-mlnni", "2"], "categories": ["-cat", "8"]}


def summarize_calls(ref, trial):
    def pairs(result):
        calls = {(a, b): confidence for a, b, confidence in result.ortholog_pair_confidence}
        if len(calls) != len(result.ortholog_pairs) or calls.keys() != set(result.ortholog_pairs):
            raise ValueError("Incomplete pair confidence")
        return calls

    def groups(result):
        return {frozenset(g) for g in result.root_groups}

    a, b = pairs(ref), pairs(trial)
    return dict(pairs=len(b), lost=len(a.keys()-b.keys()), added=len(b.keys()-a.keys()),
                confidence_changes=sum(a[k] != b[k] for k in a.keys() & b.keys()),
                same_groups=groups(ref) == groups(trial))


def compare(path, tree_hash, species_tree, species, out, executable, order):
    family = path.stem
    folder = path.parents[1]
    receipt = json.loads((folder/"checkpoints"/(family+".json")).read_text())
    archived = folder/"gene_trees"/(family+".raw.nwk")
    if (receipt["family_id"] != family or receipt["status"] != "complete"
            or receipt["species_tree_sha256"] != tree_hash
            or receipt["raw_tree_sha256"] != digest(archived)):
        raise ValueError(f"Wrong tree inputs: {family}")
    genes = receipt["genes"]
    tokens = phy._gene_tokens(genes)
    raw = phy._read_fasta(path)
    if set(raw) != set(tokens):
        raise ValueError(f"Marker identifiers changed: {family}")
    alignment = folder/"alignments"/path.name
    row = dict(family=family, genes=len(genes), sha256=digest(alignment),
               width=validate(raw, alignment), order=order, runs={})
    owners = {g: species[g] for g in genes}
    reconciled = {}
    reference = topology(archived)
    for key in order:
        dest = out / f"{family}.{key}.nwk"
        cmd = [executable, "-lg", *SETTINGS[key], str(alignment)]
        times = run(cmd, dest)
        if key == "reference" and digest(dest) != receipt["raw_tree_sha256"]:
            raise ValueError(f"Cannot reproduce archived FastTree control: {family}")
        tree = phy._root_external_gene_tree(dest.read_text(), tokens, species_tree, owners)
        reconciled[key] = phy.reconcile_gene_tree(
            tree, species_tree, owners, family_id=family, root_duplication_rule="species_overlap",
            pair_orthology_rule="positive_paralogy")
        row["runs"][key] = dict(**times, sha256=digest(dest), same_clades=topology(dest) == reference)
    for key in order:
        row["runs"][key].update(summarize_calls(reconciled["reference"], reconciled[key]))
    if digest(alignment) != row["sha256"]:
        raise ValueError("Alignment changed during trial")
    return row


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    cpus = pin_cores(1)
    os.environ["OMP_NUM_THREADS"] = "1"
    executable = shutil.which("FastTree")
    source, original, files, _, _ = check_source(args.archive)
    folder = original/"orthohmm_phylogeny"
    tree_path = folder/"species_tree.rooted.nwk"
    tree = phy.parse_species_tree(tree_path, files).tree
    species = {}
    for filename in files:
        with (source/filename).open() as f:
            for line in f:
                if line.startswith(">"):
                    gene = line[1:].split()[0]
                    if gene in species:
                        raise ValueError("Duplicate gene")
                    species[gene] = phy.canonical_species_name(filename)
    selected = sample(folder/"candidate_fastas", 48)
    orders = list(itertools.permutations(SETTINGS))
    args.out.mkdir()
    tree_hash = digest(tree_path)
    settings = dict(cpus=cpus, tree=tree_hash, executable=executable,
                    binary=digest(Path(executable)), model="LG", options=SETTINGS,
                    families=[p.stem for p in selected], pipeline=digest(Path(phy.__file__)))
    (args.out/"settings.json").write_text(json.dumps(settings, indent=2))
    with (args.out/"pilot.jsonl").open("x") as f:
        for i, path in enumerate(selected):
            row = compare(path, tree_hash, tree, species, args.out, executable, orders[i % len(orders)])
            print(json.dumps(row), file=f, flush=True)


if __name__ == "__main__":
    main()
