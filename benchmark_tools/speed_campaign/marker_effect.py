"""Isolate species-tree effects before applying satellite membership constraints."""
import argparse
from collections import Counter
import hashlib
from pathlib import Path

from audit_transfer import gene_species, phy, read, tree_hashes
from profile_cli import digest, pin_cores
from replay_qfo import check, write_json


def contrast(first, second):
    a, b = [{(x, y): confidence for x, y, confidence in row.ortholog_pair_confidence}
            for row in (first, second)]
    for table, result in ((a, first), (b, second)):
        if len(table) != len(result.ortholog_pairs) or set(table) != set(result.ortholog_pairs):
            raise ValueError("Incomplete confidence table")
    changed = sum(a[p] != b[p] for p in a.keys() & b.keys())
    return dict(reference_pairs=len(a), trial_pairs=len(b), removed=len(a.keys()-b.keys()),
                added=len(b.keys()-a.keys()), confidence_changes=changed,
                changed_confidence_families=int(changed > 0),
                changed_pair_families=int(a.keys() != b.keys()),
                changed_group_families=int(first.root_groups != second.root_groups))


def reconcile(raw, genes, species, tree, name):
    owners = {g: species[g] for g in genes}
    rooted = phy._root_external_gene_tree(raw, phy._gene_tokens(genes), tree, owners,
                                          gene_tree_support_mode="legacy")
    text = rooted.as_string(schema="newick", suppress_rooting=False,
                            suppress_internal_node_labels=False, preserve_spaces=True)
    result = phy.reconcile_gene_tree(rooted, tree, owners, family_id=name,
                                     root_duplication_rule="species_overlap",
                                     pair_orthology_rule="positive_paralogy")
    hashes = [hashlib.sha256((s.strip()+"\n").encode()).hexdigest()
              for s in (text, result.annotated_newick)]
    return result, hashes


def run(archive, trial, destination):
    destination.mkdir()
    pin_cores(1)
    receipt = read(trial/"inputs.json")
    candidate = receipt["candidate"]
    check(candidate)
    old = archive/"benchmarks/results/qfo_corrected_factorial_v1/cells/p1_c1_r1/orthohmm_phylogeny"
    new = trial/"orthohmm_phylogeny"
    before = read(old/"provenance_manifest.json")
    if (before["input_cluster_sha256"] != candidate["sha256"] or
            [r["filename"] for r in before["input_proteomes"]] != receipt["files"] or
            before["root_duplication_rule"] != "species_overlap" or
            before["pair_orthology_rule"] != "positive_paralogy"):
        raise ValueError("Different reference")
    source = archive/"benchmarks/work/qfo_corrected_inputs_20260918"
    for row in before["input_proteomes"]:
        if row["sha256"] != digest(source/row["filename"]):
            raise ValueError("Changed proteome")
    species = gene_species(source, receipt["files"])
    clusters = {f"Family{i:07d}": genes for i, genes in
                enumerate(phy._read_clusters(Path(candidate["path"])))}
    trees = []
    hashes = []
    for path in (old, new):
        checkpoint = read(path/"species_tree_inference/checkpoint.json")
        for field in ("selected_family_ids", "placement_family_ids", "minimum_core_taxa"):
            if checkpoint[field] != before["species_tree_inference"][field]:
                raise ValueError("Different marker set: "+field)
        tree = path/"species_tree.rooted.nwk"
        if checkpoint["status"] != "complete" or checkpoint["species_tree_sha256"] != digest(tree):
            raise ValueError("Unverified species tree")
        hashes.append(digest(tree))
        trees.append(phy.parse_species_tree(tree, receipt["files"]).tree)
    if before["species_tree_sha256"] != hashes[0] or hashes[0] == hashes[1]:
        raise ValueError("Wrong tree contrast")
    inventory = tree_hashes(old, clusters, hashes[0])
    counts = Counter()
    paths = sorted((old/"checkpoints").glob("*.json"))
    if len(paths) != before["results"]["reconciled_families"]:
        raise ValueError("Family count mismatch")
    for file in paths:
        name = file.stem
        record = read(file)
        raw = (old/"gene_trees"/(name+".raw.nwk")).read_text()
        (a, control), (b, alternative) = [reconcile(raw, clusters[name], species, tree, name)
                                          for tree in trees]
        if control != [record["rooted_tree_sha256"], record["annotated_tree_sha256"]]:
            raise ValueError("Could not reproduce control: "+name)
        counts.update(contrast(a, b))
        counts["changed_rooted_files"] += control[0] != alternative[0]
        counts["changed_annotated_files"] += control[1] != alternative[1]
        counts["families"] += 1
        if counts["families"] % 2000 == 0:
            print(counts["families"], flush=True)
    result = dict(species_trees=hashes, control_inventory=inventory, **counts)
    write_json(destination/"contrast.json", result)
    print(result)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("archive", "trial", "destination"):
        parser.add_argument(name, type=Path)
    run(**vars(parser.parse_args()))
