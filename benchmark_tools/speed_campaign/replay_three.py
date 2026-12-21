"""Supporting Three Kingdoms screen: BUSCO-restricted co-membership only."""
import argparse
from pathlib import Path

# Bind the selected build before legacy scorers prepend their repository to sys.path.
from evaluate_replay import gene_species
from replay_qfo import digest, frozen, infer, pin_cores, verify_replay, write_json
from benchmark_tools.audit_three_kingdoms_pair_counts import compare, count, partition
from benchmark_tools.run_membership_hillclimb import score_three_kingdoms
from benchmark_tools.summarize_three_kingdoms_parity import parse_score


PANEL = "beba94cba53eef41c76c9d525eed48fb52287b98fc7e632c11c2894319e8a75a"
PROVENANCE = "04852074bfaf4f67f5c8391040ba7abfa962cc2c72ecc8539ac77dce20bc4d81"
MERGES = "ffd8a5df7f9742826353bf0a926b5297c133670d4e80a1036fc1fc08be2e05a9"
SCORER = "842e199e184ba631dc902b3410eb7b81c4f8dd15aa0868f2311a47faeaf5e37d"
SEQ = "orthohmm_high_sensitivity"
PHY = "orthohmm_phylogeny_satellite_v2"
CLUSTERS = "orthohmm_working_res/orthohmm_edges_clustered.txt"


def assess(reference, prediction, genes, reported):
    if partition(prediction)[0].keys() != genes:
        raise ValueError("Incomplete or changed inference universe")
    scores = count(reference, prediction)
    compare(scores, reported)
    if scores["reference_genes_in_prediction"] != scores["reference_genes"]:
        raise ValueError("Missing BUSCO genes")
    return scores


def preflight(root):
    panel = frozen(root/"benchmark_tools/results/three_kingdoms_parity_20260907.json", PANEL)
    dataset = panel["dataset"]
    folder = root/"three_kingdoms"
    reference = folder/"busco/reference_orthogroups.txt"
    if digest(reference) != dataset["reference_sha256"] or digest(folder/"score_against_busco.py") != SCORER:
        raise ValueError("Changed reference or BUSCO scorer")
    rows = {m["key"]: m for m in panel["methods"]}
    output = root/rows[PHY]["result_dir"]/"output"
    original = output/"orthohmm_phylogeny"
    provenance = frozen(original/"provenance_manifest.json", PROVENANCE)
    source = folder/"input"
    files = [f["filename"] for f in provenance["input_proteomes"]]
    if (len(files) != dataset["proteomes"] or sorted(files) != sorted(p.name for p in source.glob("*.fasta"))
            or any(digest(source/f["filename"]) != f["sha256"] for f in provenance["input_proteomes"])):
        raise ValueError("Wrong Three Kingdoms inputs")
    genes = set(gene_species(source, files))
    candidate = output/"orthohmm_working_res/phylogeny_candidate_superfamilies.txt"
    constraints = frozen(candidate.with_name("phylogeny_candidate_merges.json"), MERGES)
    if (len(genes) != dataset["proteins"] or digest(candidate) != provenance["input_cluster_sha256"]
            or len(constraints) != provenance["membership_reconciliation"]["constraints"]
            or partition(candidate)[0].keys() != genes):
        raise ValueError("Changed Three Kingdoms candidate panel")

    before = {}
    for key, native in ((SEQ, "orthohmm_orthogroups.txt"), (PHY, CLUSTERS)):
        row = rows[key]
        path = root/row["result_dir"]
        groups, score = path/"orthogroups.txt", path/"score.txt"
        if (digest(groups) != row["provenance"]["orthogroups_sha256"]
                or digest(path/"output"/native) != digest(groups)
                or digest(score) != row["provenance"]["score_sha256"]):
            raise ValueError("Historical products differ: "+key)
        before[key] = assess(reference, groups, genes, parse_score(score))
        compare(before[key], row["score"])
    receipt = dict(panel=PANEL, reference=dataset["reference_sha256"], files=files, scorer=SCORER,
                   candidate=dict(path=str(candidate), sha256=provenance["input_cluster_sha256"]),
                   provenance=PROVENANCE, merges=MERGES, before=before)
    return receipt, original, source, constraints, genes, reference


def assessment(folder, receipt, genes, reference):
    path = folder/CLUSTERS
    after = assess(reference, path, genes, parse_score(folder/"busco_score.txt"))
    before = receipt["before"][PHY]
    delta = {k: after[k]-before[k] for k in after}
    return dict(after=after, delta=delta, score_sha256=digest(folder/"busco_score.txt"))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("out", type=Path)
    operation = parser.add_mutually_exclusive_group(required=True)
    operation.add_argument("--preflight", action="store_true")
    operation.add_argument("--retree-two", action="store_true")
    args = parser.parse_args()
    cpus = pin_cores(1 if args.preflight else 32)
    root, out = args.archive.resolve(), args.out.resolve()
    out.mkdir()
    receipt, original, source, constraints, genes, reference = preflight(root)
    write_json(out/"inputs.json", receipt)
    print(receipt["before"], flush=True)
    if args.preflight:
        return
    replay = infer(receipt, original, source, constraints, "mafft", out, cpus, retree_two=True)
    write_json(out/"replay.json", replay)
    verify_replay(out, replay)
    score_three_kingdoms(root, out/CLUSTERS, out)
    result = assessment(out, receipt, genes, reference)
    write_json(out/"assessment.json", result)
    print(result)


if __name__ == "__main__":
    main()
