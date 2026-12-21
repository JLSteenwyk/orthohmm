"""Conditional marker diagnostic, reusing only audited retree_two raw gene trees."""
import argparse
from pathlib import Path
import shutil

import audit_family_replay
import audit_transfer
from canonical_alignment import read
from evaluate_replay import assessment, compare_pairs, gene_species
from panel_check import partition_hash
from profile_cli import digest, pin_cores
from replay_orthobench import check_source, MERGES, score_orthobench
from replay_qfo import (PhylogenyConfig, phy, replay_evidence, validate_partition,
                        write_json)
import replay_three

TREE = "orthohmm_phylogeny"
PREDICTION = "orthohmm_working_res/orthohmm_edges_clustered.txt"


def prepare(archive, panel, donor, pilot):
    reference = []
    if panel == "orthobench":
        source, original, files, candidate, constraints = check_source(archive)
        control = original/TREE
        audit = audit_family_replay.audit(archive, donor, "retree_two", pilot)
        receipt = dict(files=files, candidate={"sha256": digest(candidate)}, merges=MERGES)
    else:
        receipt, control, source, constraints, *reference = audit_transfer.preflight(
            archive, panel, "marker_check")
        candidate = Path(receipt["candidate"]["path"])
        audit = audit_transfer.audit(archive, panel, donor, "retree_two", pilot)
    return receipt, control, source, candidate, constraints, audit, reference


def copy_raw(donor, trees):
    for name in ("gene_trees", "checkpoints"):
        (trees/name).mkdir(parents=True)
    for record in (donor/"checkpoints").glob("*.json"):
        raw = donor/"gene_trees"/(record.stem+".raw.nwk")
        shutil.copyfile(record, trees/"checkpoints"/record.name)
        shutil.copyfile(raw, trees/"gene_trees"/raw.name)


def verify_genes(donor, trees, summary, reference):
    count = reference["reconciled_families"]
    ids = {p.stem for p in (donor/"checkpoints").glob("*.json")}
    if (not count or len(ids) != count or summary["reconciled_families"] != count
            or summary["checkpoint_hits"] != count or summary["remapped_checkpoint_hits"]
            or summary["species_tree_checkpoint_hit"]
            or ids != {p.stem for p in (trees/"checkpoints").glob("*.json")}
            or any((trees/"candidate_fastas").glob("*.faa"))):
        raise ValueError("Expected exact same-family raw gene-tree reuse only")
    tree_hash = digest(trees/"species_tree.rooted.nwk")
    hashes = {}
    for family in ids:
        path = Path("checkpoints")/(family+".json")
        before, after = read(donor/path), read(trees/path)
        for field in ("genes", "tree_input_sha256", "raw_tree_sha256", "gene_tree_support_mode"):
            if before[field] != after[field]:
                raise ValueError("Different gene tree input or raw result: "+family)
        if (after["species_tree_sha256"] != tree_hash or after["family_id"] != family
                or after["status"] != "complete"):
            raise ValueError("Wrong reconciliation checkpoint")
        for suffix, key in (("raw", "raw"), ("rooted", "rooted"), ("reconciled", "annotated")):
            name = family+"."+suffix+".nwk"
            hashes[name] = digest(trees/"gene_trees"/name)
            if hashes[name] != after[key+"_tree_sha256"]:
                raise ValueError("Tree hash mismatch: "+name)
    if set(hashes) != {p.name for p in (trees/"gene_trees").glob("*.nwk")}:
        raise ValueError("Unexpected gene tree inventory")
    return partition_hash(sorted(hashes.items()))


def marker_hashes(trees, provenance, taxa):
    audit_transfer.markers(trees, provenance, taxa)
    folder = trees/"species_tree_inference"
    paths = [trees/"species_tree.rooted.nwk", folder/"species_tree.raw.nwk",
             folder/"species_tree_alignment.faa"]
    for name in ("candidate_fastas", "alignments"):
        paths.extend((folder/name).glob("*.faa"))
    return {str(p.relative_to(trees)): digest(p) for p in paths}


def validate(control, donor, trees, species):
    before, after = [read(t/"provenance_manifest.json") for t in (control, trees)]
    summary = read(trees/"reconciliation_summary.json")
    if summary != after["results"] or after["gene_tree_support_mode"] != "legacy":
        raise ValueError("Unexpected reconciliation settings or results")
    inventory = verify_genes(donor, trees, summary, before["results"])
    # Check the same non-reuse invariants as a transfer replay. The single
    # allowed exception, direct raw-tree hits, was verified independently.
    audit_transfer.compare_settings(before, {**after, "results": dict(summary, checkpoint_hits=0)})
    matrix, trial = [marker_hashes(t, p, set(species.values()))
                     for t, p in ((control, before), (trees, after))]
    if matrix != trial:
        raise ValueError("Auto marker inputs, alignments or species inference changed")
    return dict(trees=inventory, markers=partition_hash(sorted(matrix.items())),
                summary=summary, membership=after["membership_reconciliation"],
                versus_auto=compare_pairs(control, trees, species),
                versus_retree_two=compare_pairs(donor, trees, species))


def run(archive, panel, donor, pilot, out, readback):
    cpus = pin_cores(1 if readback else 4)
    receipt, control, source, candidate, constraints, audit, reference = prepare(archive, panel, donor, pilot)
    files = receipt["files"]
    prediction = out/PREDICTION
    trees = out/TREE
    if not readback:
        out.mkdir()
        write_json(out/"inputs.json", receipt)
        prediction.parent.mkdir()
        shutil.copyfile(candidate, prediction)
        if digest(prediction) != receipt["candidate"]["sha256"]:
            raise ValueError("Wrong candidate partition")
        copy_raw(donor/TREE, trees)
        config = PhylogenyConfig(mode="reconcile", species_tree_mode="infer", aligner="mafft",
                                 species_tree_rooting="min_variance", root_duplication_rule="species_overlap",
                                 pair_orthology_rule="positive_paralogy",
                                 satellite_membership_rule="high_confidence_pair")
        phy.run_phylogeny_stage(str(source), str(out), files, config,
                                cpu=len(cpus), membership_constraints=constraints)
    if read(out/"inputs.json") != receipt:
        raise ValueError("Original inputs changed")
    result = validate(control, donor/TREE, trees, gene_species(source, files))
    result.update(panel=panel, diagnostic="auto_markers_reused_retree_two_gene_trees",
                  timing_eligible=False, donor=str(donor), donor_audit=audit,
                  pipeline=digest(Path(phy.__file__)), script=digest(Path(__file__)),
                  partition=validate_partition(candidate, prediction),
                  # No override during this replay; the donor records its own policy.
                  policy=None, evidence=replay_evidence(out, False))
    if panel == "orthobench":
        scores = [score_orthobench(archive, path) for path in
                  (control.parent/PREDICTION, prediction)]
        if scores[0]["references"] != scores[1]["references"] or scores[0]["details"]["refogs"] != 70:
            raise ValueError("OrthoBench reference mismatch")
        result["orthobench"] = assessment(*(s["details"] for s in scores))
    elif panel in ("three", "ygob"):
        if panel == "three" and not readback:
            replay_three.score_three_kingdoms(archive, prediction, out)
        result[panel] = audit_transfer.check_scores(panel, out, receipt, reference, create=not readback)
    if not readback:
        write_json(out/"replay.json", result)
    if read(out/"replay.json") != result:
        raise ValueError("Different diagnostic results")
    print({k:result[k] for k in ("summary", "versus_auto", "versus_retree_two", panel)
           if k in result})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("panel", choices=("orthobench", "qfo", "ygob", "three"))
    for key in ("donor", "pilot", "out"):
        parser.add_argument(key, type=Path)
    parser.add_argument("--readback", action="store_true")
    run(**vars(parser.parse_args()))
