"""Read back the fresh canonical QfO control against retained October evidence."""
import argparse
from pathlib import Path
from tempfile import TemporaryDirectory

from audit_transfer import inventory
from canonical_alignment import check_trial, inspect, read, validate
from canonical_qfo import PROVENANCE, REPORT, check, frozen, write_json
from evaluate_replay import compare_pairs, gene_species, pair_rows, phy
from panel_check import canonical, partition_hash, read_groups
from profile_cli import digest, pin_cores
from protected_markers import marker_hashes, TREE
from sample_search import qfo_inputs
from alignment_pilot import validate as check_alignment

WORK = "orthohmm_working_res"
HITS = "high_sensitivity_checkpoint"
CANDIDATES = "phylogeny_candidate_superfamilies.txt"
PREDICTION = "orthohmm_edges_clustered.txt"
RETAINED = {"orthohmm_root_hogs.tsv", "orthohmm_pairwise_orthologs.tsv",
            "orthohmm_pairwise_orthologs_confidence.tsv"}
OLD_MARKERS = "9fee55de413663446a452be8d0adc652b513d8dd351b2cdf0688e2743fa0fb07"


def hit_files(work, manifest):
    files = manifest["files"]
    expected = {"gene_names.txt", "gene_to_species.npy", "hit_queries.npy",
                "hit_targets.npy", "hit_scores.npy"}
    if not manifest["complete"] or set(files) != expected:
        raise ValueError("Incomplete checkpoint")
    hashes = {name:digest(work/HITS/name) for name in files}
    if hashes != {k:v["sha256"] for k,v in files.items()}:
        raise ValueError("Changed checkpoint files")
    return hashes


def group_check(path, species, count=None):
    groups = canonical(read_groups(path, False), species)
    if count is not None and len(groups) != count:
        raise ValueError("Unexpected group count")
    return partition_hash(groups)


def reconstruct(folder, selected, candidates, species):
    parts = {name:[] for name in sorted(set(species.values()))}
    for family in selected:
        tokens = phy._gene_tokens(candidates[family])
        path = folder/"alignments"/(family+".faa")
        original = phy._read_fasta(folder/"candidate_fastas"/path.name)
        if set(tokens) != set(original):
            raise ValueError("Wrong marker identifiers")
        check_alignment(original, path)
        aligned = phy._read_fasta(path)
        records = {species[gene]: aligned[key] for key, gene in tokens.items()}
        if len(records) != len(tokens):
            raise ValueError("Repeated marker species")
        width, = set(map(len, records.values()))
        for name in parts:
            parts[name].append(records.get(name, "-"*width))
    actual = "".join(f">s{i:08d}\n{''.join(rows)}\n" for i, rows in enumerate(parts.values()))
    if actual.encode() != (folder/"species_tree_alignment.faa").read_bytes():
        raise ValueError("Cannot reconstruct archived supermatrix from recorded markers")


def archived_markers(trees, provenance, previous, candidate, species):
    # The October work directory was seeded with a different run's checkpoint
    # tree. Only allow extra files identical to that specific 26-marker panel.
    taxa = set(species.values())
    old = read(previous/"provenance_manifest.json")
    prior_files = marker_hashes(previous, old, taxa)
    if partition_hash(sorted(prior_files.items())) != OLD_MARKERS:
        raise ValueError("Unexpected source of retained markers")
    directory = "species_tree_inference"
    selected = provenance["species_tree_inference"]["selected_family_ids"]
    unused = set(old["species_tree_inference"]["selected_family_ids"])
    if unused.intersection(selected):
        raise ValueError("Ambiguous retained marker")
    for category in ("candidate_fastas", "alignments"):
        folder = trees/directory/category
        if {p.stem for p in folder.glob("*.faa")} != set(selected) | unused:
            raise ValueError("Unexpected historical marker inventory")
        for family in unused:
            path = folder/(family+".faa")
            if digest(path) != prior_files[str(path.relative_to(trees))]:
                raise ValueError("Unattributed extra marker")
    candidates = {f"Family{i:07d}":genes for i,genes in enumerate(phy._read_clusters(candidate))
                  if f"Family{i:07d}" in selected}
    reconstruct(trees/directory, selected, candidates, species)
    # Validate a read-only projection using the unchanged fresh-run verifier.
    with TemporaryDirectory() as tmp:
        root = Path(tmp)
        paths = [Path("species_tree.rooted.nwk")]
        paths.extend(Path(directory)/name for name in
                     ("species_tree.raw.nwk", "species_tree_alignment.faa", "checkpoint.json"))
        paths.extend(Path(directory)/sub/(name+".faa") for name in selected
                     for sub in ("candidate_fastas", "alignments"))
        for rel in paths:
            (root/rel).parent.mkdir(exist_ok=True, parents=True)
            (root/rel).symlink_to((trees/rel).resolve(strict=True))
        return marker_hashes(root, provenance, taxa), sorted(unused)


def historical(archive, species):
    folder = archive/"benchmarks/results/canonical_downstream_r1_v1_20261014"
    report = frozen(folder/"results.json", REPORT)
    row, = [r for r in report["arms"] if r["dataset"] == "QfO" and r["label"] == "canonical"]
    base = folder/"QfO/canonical"
    native = base/"native"
    trees = native/TREE
    provenance = frozen(trees/"provenance_manifest.json", PROVENANCE)
    summary = provenance["results"]
    if read(trees/"reconciliation_summary.json") != summary:
        raise ValueError("Archived tree summary changed")
    candidate = row["candidate"]
    expansion = candidate["expansion"]
    record = row["ordering"]["manifest"]
    for r in [record, candidate["candidate_partition"], candidate["membership_constraints"],
              candidate["seed_partition"], *row["outputs"]]:
        check(r)
    manifest = read(Path(record["path"]))
    if (manifest["genes"] != len(species)
            or {Path(r["path"]) for r in row["outputs"]} != {trees/k for k in RETAINED}):
        raise ValueError("Wrong gene count or native outputs")
    work = base/"candidate"/WORK
    artifacts = {name:digest(work/name) for name in
                 (CANDIDATES, "phylogeny_candidate_merges.json", "phylogeny_candidate_seeds.tsv")}
    if (artifacts[CANDIDATES] != candidate["candidate_partition"]["sha256"]
            or artifacts[CANDIDATES] != provenance["input_cluster_sha256"]
            or artifacts["phylogeny_candidate_merges.json"] != candidate["membership_constraints"]["sha256"]
            or expansion["merges"] != provenance["membership_reconciliation"]["constraints"]
            or expansion["seed_families"] - expansion["merges"] != summary["candidate_families"]):
        raise ValueError("Candidate or constraint provenance mismatch")
    # October reused most gene trees. Check final pairs and species products,
    # not completeness of fresh gene alignment directories or scorer success.
    old = archive/"benchmarks/results/qfo_corrected_factorial_v1/cells/p1_c1_r1"/TREE
    markers, extras = archived_markers(trees, provenance, old, work/CANDIDATES, species)
    pairs = sum(1 for _ in pair_rows(trees, species))
    evidence = dict(hits=hit_files(base/"ordered"/WORK, manifest), accepted=manifest["hits"],
                    seed=group_check(Path(candidate["seed_partition"]["path"]), species,
                                     expansion["seed_families"]),
                    candidates=artifacts, partition=group_check(native/WORK/PREDICTION, species),
                    pairs=pairs, outputs={p:digest(trees/p) for p in RETAINED},
                    markers=markers, retained_unused_markers=extras,
                    historical_reuse=summary["checkpoint_hits"])
    return trees, evidence


def differences(prior, current):
    changed = {}
    for section in ("candidates", "hits", "outputs", "markers"):
        a, b = prior[section], current[section]
        if not a or not b:
            raise ValueError("Missing inventory: "+section)
        changed[section] = sorted(k for k in set(a)|set(b) if a.get(k) != b.get(k))
    for field in ("partition", "pairs", "accepted"):
        changed[field] = current[field] != prior[field]
    return changed


def fresh(run, species, inputs, cores=32):
    manifest = read(run/"manifest.json")
    check_trial(run, manifest, "exact")
    trace = inspect(run)
    if (inputs != trace["inputs"] or not trace["raw_scores"] or len(trace["expansion"]) != 2
            or len(trace["pairs"]) != len(inputs)**2 or len(set(manifest["cpus"])) != cores
            or manifest["flags"][manifest["flags"].index("-c")+1] != str(cores)):
        raise ValueError("Wrong fresh run or incomplete HMM trace")
    panel = validate(run, "new-phy")
    work = run/"out"/WORK
    trees = run/"out"/TREE
    hits = read(work/HITS/"manifest.json")
    clusters = {f"Family{i:07d}": genes for i, genes in enumerate(phy._read_clusters(work/CANDIDATES))}
    provenance, _, _, families = inventory(trees, clusters, set(species.values()))
    if (hits["genes"] != len(species) or hits["hits"] != sum(r["kept"] for r in trace["pairs"])
            or digest(work/CANDIDATES) != provenance["input_cluster_sha256"]
            or {r["filename"]:r["sha256"] for r in provenance["input_proteomes"]} != inputs
            or group_check(work/PREDICTION, species) != panel["partition"]):
        raise ValueError("Fresh inputs or outputs do not reproduce")
    return dict(panel=panel, families=families, hits=hit_files(work, hits), accepted=hits["hits"],
                candidates={p:digest(work/p) for p in
                            (CANDIDATES, "phylogeny_candidate_merges.json", "phylogeny_candidate_seeds.tsv")},
                graph=digest(work/"orthohmm_edges.txt"), partition=panel["partition"],
                markers=marker_hashes(trees, provenance, set(species.values())),
                outputs={p:digest(trees/p) for p in RETAINED}, pairs=provenance["results"]["ortholog_pairs"],
                search_candidates=sum(r["count"] for r in trace["pairs"]),
                expansion=trace["expansion"], profile=digest(run/"profile.json"))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--run", type=Path)
    args = parser.parse_args()
    pin_cores(1)
    if args.output.exists():
        raise FileExistsError(args.output)
    archive = args.archive.resolve()
    source, inputs = qfo_inputs(archive)
    species = gene_species(source, list(inputs))
    old, prior = historical(archive, species)
    report = dict(archive=prior, reference=REPORT, provenance=PROVENANCE)
    if args.run:
        run = args.run.resolve()
        current = fresh(run, species, inputs)
        report.update(fresh=current, changed=differences(prior, current),
                      pair_comparison=compare_pairs(old, run/"out"/TREE, species))
        print(report["changed"], report["pair_comparison"])
    write_json(args.output, report)
    print(prior["accepted"], prior["pairs"], digest(args.output))


if __name__ == "__main__":
    main()
