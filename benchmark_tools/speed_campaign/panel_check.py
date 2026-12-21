"""Run after measurement; reject partial outputs or mislabeled inference modes."""
import hashlib
import json
from pathlib import Path
import re
from datetime import datetime
from itertools import combinations

from benchmark_tools.audit_orthofinder_pair_tables import read_table
from benchmark_tools.audit_ob_orthofinder_provenance import canonical, read_groups, species_ids
from benchmark_tools.orthofinder_mcl_to_orthogroups import iter_mcl_clusters, load_sequence_ids
from benchmark_tools.restore_orthofinder_ids import orthofinder_identifier
from compare_profiles import outputs
from profile_cli import digest


def partition_hash(groups):
    h = hashlib.sha256()
    for group in groups:
        h.update(json.dumps(group, separators=(",", ":")).encode() + b"\n")
    return h.hexdigest()


def input_ids(folder):
    genes = set()
    for path in sorted(folder.iterdir()):
        count = len(genes)
        with path.open() as f:
            for line in f:
                if line.startswith(">"):
                    name = line[1:].split()[0]
                    if name in genes:
                        raise ValueError("Repeated input ID")
                    genes.add(name)
        if len(genes) == count:
            raise ValueError("No sequences in input")
    return genes


def required(path):
    if not path.is_file() or not path.stat().st_size:
        raise ValueError(f"Missing or empty {path}")
    return path


def of_times(log, phy):
    stamps = {}
    for line in log.splitlines():
        m = re.match(r"^(\d{4}-\d\d-\d\d \d\d:\d\d:\d\d) : (.*)$", line)
        if m:
            stamps.setdefault(m[2].strip(), datetime.fromisoformat(m[1]))
    events = ["Starting OrthoFinder v3.1.5", "Done all-versus-all sequence search",
              "Ran MCL", "Done orthogroups"]
    tree_events = ["Starting MSA/Trees", "Done MSA/Trees", "Starting STRIDE",
                   "Starting reconciliation and orthologues", "Done writing files"]
    if phy:
        events.extend(tree_events)
    elif any(event in stamps for event in tree_events):
        raise ValueError("Sequence-only comparator entered phylogenetic stages")
    if any(name not in stamps for name in events):
        raise ValueError(f"Missing OrthoFinder events: {set(events)-stamps.keys()}")
    times = {event: (stamps[event]-stamps[events[0]]).total_seconds() for event in events}
    if list(times.values()) != sorted(times.values()):
        raise ValueError("OrthoFinder timestamps out of order")
    return times


def of_relations(folder, species, mapping):
    from Bio import Phylo

    names = {i: Path(f).stem for i, f in species.items()}
    owners = {orthofinder_identifier(gene): names[int(idx.split("_")[0])]
              for idx, gene in mapping.items()}
    tips = sorted(names.values())
    tree = Phylo.read(folder/"Species_Tree/SpeciesTree_rooted.txt", "newick")
    leaves = [node.name for node in tree.get_terminals()]
    if not all(leaves) or sorted(leaves) != tips or len(set(tips)) != len(tips):
        raise ValueError("Species tree does not match input taxa")
    clades = sorted(sorted(t.name for t in node.get_terminals()) for node in tree.find_clades())
    directory = folder/"Orthologues"
    tables = list(directory.glob("Orthologues_*/*.tsv"))
    if (len(tables) != len(tips)*(len(tips)-1)
            or sorted(p.stem for p in directory.glob("*.tsv")) != tips):
        raise ValueError("Unexpected orthologue table inventory")

    def relations(a, b):
        path = directory/f"Orthologues_{a}"/f"{a}__v__{b}.tsv"
        return read_table(required(path), a, b, owners)[0]

    # Keep memory bounded by one taxon pair. Hash distinct gene pairs,
    # independent of native table order and many-to-many row grouping.
    inventory = []
    count = 0
    for a, b in combinations(tips, 2):
        forward = relations(a, b)
        if forward != relations(b, a):
            raise ValueError(f"Inconsistent orthologue directions for {a} and {b}")
        inventory.append((a, b, partition_hash(sorted(forward))))
        count += len(forward)
    return dict(pair_set=partition_hash(inventory), distinct_pairs=count,
                rooted_topology=partition_hash(clades))


def of_check(root, phy, genes):
    times = of_times((root/"native.log").read_text(), phy)
    folder, = (root/"out").glob("Results_*")
    work = folder/"WorkingDirectory"
    species = species_ids(work/"SpeciesIDs.txt")
    if set(species.values()) != {f.name for f in (root/"input").iterdir()}:
        raise ValueError("Wrong species inventory")
    mapping = load_sequence_ids(work/"SequenceIDs.txt")
    if set(mapping.values()) != genes or len(mapping) != len(genes):
        raise ValueError("Wrong OrthoFinder sequence inventory")
    original = {orthofinder_identifier(g): g for g in genes}
    if len(original) != len(genes):
        raise ValueError("Ambiguous sanitized identifiers")
    path = required(folder/"Orthogroups/Orthogroups.txt")
    groups = canonical(([original[g] for g in group] for group in read_groups(path, True)), genes)
    matrix = required(work/"clusters_OrthoFinder_I1.2.txt_id_pairs.txt")
    mcl = canonical(([mapping[i] for i in row] for row in iter_mcl_clusters(matrix)), genes)
    tree = folder/"Species_Tree/SpeciesTree_rooted.txt"
    hogs = work/"N0.ids.tsv"
    pairs = list((folder/"Orthologues").glob("*.tsv"))
    phy_outputs = {}
    if phy:
        required(tree)
        required(hogs)
        if len(pairs) != len(species) or not all(required(p) for p in pairs):
            raise ValueError("Incomplete orthologue tables")
        phy_outputs = dict(pairs=hashlib.sha256(json.dumps(
            {p.name: digest(p) for p in pairs}, sort_keys=True).encode()).hexdigest(),
            tree=digest(tree), **of_relations(folder, species, mapping))
    elif groups != mcl or tree.exists() or hogs.exists() or pairs:
        raise ValueError("Not a pre-phylogenetic MCL partition")
    return dict(groups=len(groups), partition=partition_hash(groups), mcl=partition_hash(mcl),
                stages_elapsed_s=times, output=digest(path), **phy_outputs)


def family_files(trees, count, gene_trees):
    candidates = {p.stem for p in (trees/"candidate_fastas").glob("*.faa")}
    if len(candidates) != count:
        raise ValueError(f"Wrong number of families in {trees}")
    files = []
    for folder in ("candidate_fastas", "alignments"):
        files.extend(required(trees/folder/(name+".faa")) for name in sorted(candidates))
        if len(list((trees/folder).glob("*.faa"))) != count:
            raise ValueError(f"Unexpected files in {trees/folder}")
    if gene_trees:
        expected = {f"{name}.{kind}.nwk" for name in candidates
                    for kind in ("raw", "rooted", "reconciled")}
        if {required(p).name for p in (trees/"gene_trees").glob("*.nwk")} != expected:
            raise ValueError("Gene trees do not match aligned families")
    return files


def oh_check(root, phy, genes):
    metrics = json.loads(required(root/"metrics.json").read_text())
    if metrics["status"] != "complete" or ("phylogeny" in metrics["stages"]) != phy:
        raise ValueError("Incomplete or wrong OrthoHMM pipeline")
    if metrics["metadata"]["accuracy_profile"] != "high_sensitivity":
        raise ValueError("Unexpected accuracy profile")
    path = required(root/"out/orthohmm_orthogroups.txt")
    groups = canonical(read_groups(path, True), genes)
    trees = root/"out/orthohmm_phylogeny"
    extra = []
    result = dict(groups=len(groups), partition=partition_hash(groups), output=digest(path),
                  stages_wall_s={k: v["wall_s"] for k, v in metrics["stages"].items()})
    if phy:
        summary = json.loads(required(trees/"reconciliation_summary.json").read_text())
        if (summary["checkpoint_hits"] or summary["remapped_checkpoint_hits"]
                or summary["species_tree_checkpoint_hit"] or
                not summary["species_tree_families"] or not summary["reconciled_families"]
                or not summary["ortholog_pairs"]):
            raise ValueError("Reused or incomplete trees")
        result["tree"] = digest(required(trees/"species_tree.rooted.nwk"))
        result["pairs"] = digest(required(trees/"orthohmm_pairwise_orthologs.tsv"))
        result["events"] = digest(required(trees/"orthohmm_reconciliation_nodes.tsv"))
        markers = trees/"species_tree_inference"
        extra.extend(family_files(trees, summary["reconciled_families"], True))
        extra.extend(family_files(markers, summary["species_tree_families"], False))
        extra.extend([markers/"species_tree_alignment.faa", markers/"species_tree.raw.nwk"])
    elif trees.exists():
        raise ValueError("Unexpected phylogeny")
    files = outputs(root/"out", phy)
    files.update({str(p.relative_to(root/"out")): digest(required(p)) for p in extra})
    result.update(file_count=len(files), scientific_files=partition_hash(sorted(files.items())))
    return result


def validate(root, method):
    genes = input_ids(root/"input")
    check = of_check if method.startswith("of-") else oh_check
    return dict(genes=len(genes), **check(root, method.endswith("-phy"), genes))
