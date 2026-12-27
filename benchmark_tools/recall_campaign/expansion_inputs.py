"""R659: verify the canonical candidate-expansion contrast before tree ablation."""
import hashlib
import json
import os
from pathlib import Path
import shutil
import sys

from common import HERE, REC, SPEED, WORKING, PHY, digest, frozen, read, task_cpus, verify, write
from panel import rows
from report import table
from timed_results import fingerprint


LEDGER = "fd1037f86dfcbec424ab548a64c6b0f73fbac6c955181c22eaaa331e8ddecb28"
LABELS = ("ob","three","qfo","ygob")
CLUSTERS = "orthohmm_edges_clustered.txt"
CANDIDATES = "phylogeny_candidate_superfamilies.txt"
SEEDS = "phylogeny_candidate_seeds.tsv"
MERGES = "phylogeny_candidate_merges.json"
CONFIG = dict(mode="reconcile",species_tree_mode="infer",root_duplication_rule="species_overlap",
              pair_orthology_rule="positive_paralogy",species_tree_rooting="min_variance",
              gene_tree_support_mode="legacy")


def compact(data):
    return hashlib.sha256(json.dumps(data,sort_keys=True,separators=(",",":")).encode()).hexdigest()


def check_unions(original, expanded, mapping):
    seen = set()
    multiple = 0
    for i,(family,record) in enumerate(zip(expanded,mapping,strict=True)):
        if record["candidate_family"]!=f"Family{i:07d}":
            raise ValueError("Wrong family order")
        names = record["seed_families"].split(",")
        indices = [int(n[4:]) for n in names]
        if (indices!=sorted(set(indices)) or any(j<0 or j>=len(original) for j in indices)
                or names!=[f"Seed{j:07d}" for j in indices] or seen.intersection(indices)):
            raise ValueError("Wrong expansion sidecar")
        if tuple(sorted(g for j in indices for g in original[j]))!=family:
            raise ValueError("Candidate is not the recorded union")
        multiple += len(names)>1
        seen.update(indices)
    if len(seen)!=len(original):
        raise ValueError("Unused seeds")
    return multiple


def check_files(label):
    verify()
    import orthohmm.phylogeny_pipeline as pp
    path = HERE/"R222_ledger.tsv"
    if digest(path)!=LEDGER:
        raise ValueError("Changed scientific ledger")
    ledger, = [r for r in rows(path) if (r["dataset"],r["mode"])==(label,"phy")]
    base, seq = frozen(label), frozen(label,"seq")
    work, phy = base/"out"/WORKING, base/"out"/PHY
    manifest = read(phy/"provenance_manifest.json")
    p = read(SPEED/"head35/panel/freeze.json")
    os.environ["PATH"] = p["spec"]["path"]
    files = [r["filename"] for r in manifest["input_proteomes"]]
    inputs = {r["filename"]:r["sha256"] for r in manifest["input_proteomes"]}
    if (len(inputs)!=len(files) or inputs!={x.name:digest(x) for x in (base/"input").iterdir()}
            or inputs!=read(base/"manifest.json")["inputs"] or inputs!=read(seq/"manifest.json")["inputs"]):
        raise ValueError("Cohorts differ")
    if (any(manifest[k]!=v for k,v in CONFIG.items())
            or manifest["membership_reconciliation"]["policy"]!="high_confidence_pair"):
        raise ValueError("Phylogeny settings changed")
    tools = {Path(v["path"]).name:v["path"] for v in manifest["tools"].values()}
    for name in ("mafft","FastTree"):
        if (tools[name]!=shutil.which(name) or digest(tools[name])!=p["identity"]["files"][tools[name]]):
            raise ValueError("Runtime changed")
    if any(digest(work/k)!=ledger[v] for k,v in ((CANDIDATES,"candidate"),(MERGES,"merges"),(SEEDS,"seeds"))):
        raise ValueError("Changed expansion data")
    for root in (base,seq):
        if (read(root/"metrics.json")["metadata"]["search_result_order"]!="canonical"
                or fingerprint(root)!=ledger["search"] or
                digest(root/"out"/WORKING/"orthohmm_edges.txt")!=ledger["edges"]):
            raise ValueError("Search or graph differs")
    return pp,files,manifest,ledger


def family_state(pp, label, files, manifest, ledger):
    base, seq = frozen(label), frozen(label,"seq")
    work, phy = base/"out"/WORKING, base/"out"/PHY
    sequences, species = pp._load_sequence_data(str(base/"input"),files)
    original = pp._read_clusters(seq/"out"/WORKING/CLUSTERS)
    expanded = pp._read_clusters(work/CANDIDATES)
    if (sum(map(len,original))!=int(ledger["genes"]) or len(sequences)!=int(ledger["genes"])
            or {s for group in original for s in group}!=sequences.keys()):
        raise ValueError("Original groups do not partition input genes")
    multiples = check_unions(original,expanded,rows(work/SEEDS))
    counts = read(base/"metrics.json")["counts"]
    if (len(original)!=counts["phylogeny_seed_families"] or
            len(expanded)!=counts["phylogeny_candidate_families"] or
            len(original)-len(expanded)!=counts["phylogeny_candidate_merges"]):
        raise ValueError("Family inventory differs")
    data = dict(original=len(original),expanded=len(expanded),multi_seed=multiples,
                n_genes=len(sequences),seed_sha=digest(seq/"out"/WORKING/CLUSTERS),
                candidate_sha=ledger["candidate"],species_sha=ledger["tree"],input_order=compact(files))
    config = pp.validate_phylogeny_config(pp.PhylogenyConfig(**CONFIG),files)
    cache = pp._load_reusable_raw_trees(phy)
    original_missing = []
    for key,families in (("expanded",expanded),("original",original)):
        markers = pp.select_species_tree_families([(f"Family{i:07d}",g) for i,g in enumerate(families)],
                                                 species,sequences,manifest["species_tree_taxa"])
        if key=="expanded" and [name for name,g in markers]!=manifest["species_tree_inference"]["selected_family_ids"]:
            raise ValueError("Expanded marker set mismatch")
        data[key+"_markers"] = len(markers)
        data[key+"_marker_genes"] = compact(sorted(g for _,g in markers))
        reused = []
        missing = []
        for i,g in enumerate(families):
            if not pp.family_requires_reconciliation(g,species):
                continue
            if g in cache:
                old = cache[g]
                if (old.tree_input_sha256!=pp._family_tree_input_hash(old.family_id,g,sequences,config)
                        or (key=="expanded" and old.family_id!=f"Family{i:07d}")):
                    raise ValueError("Raw tree key mismatch")
                reused.append((i,old.family_id,old.tree_input_sha256,old.raw_tree_sha256))
            else:
                missing.append(i)
        if key=="expanded" and (missing or len(cache)!=len(reused) or
                                 counts["phylogeny_reconciled_families"]!=len(reused)):
            raise ValueError("Incomplete raw tree archive")
        data[key+"_trees"] = len(missing)+len(reused)
        data[key+"_reuse"] = len(reused)
        data[key+"_reuse_sha"] = compact(reused)
        if key=="original":
            original_missing = [families[i] for i in missing]
    data.update(new_trees=len(original_missing),new_largest=max(map(len,original_missing),default=0),
                new_residues=sum(len(sequences[g]) for f in original_missing for g in f))
    return data


def run(name):
    label = name.split("-")[1]
    if task_cpus()!=1 or label not in LABELS:
        raise ValueError("Expected 1 core and pinned inputs")
    dest = REC/"results"/name
    dest.mkdir()
    pp, files, manifest, ledger = check_files(label)
    record = family_state(pp,label,files,manifest,ledger)
    table(dest/"sources.tsv",[record])
    write(dest/"verified.json",dict(dataset=label,job=os.environ["SLURM_JOB_ID"],script=digest(__file__),
        files={"sources.tsv":digest(dest/"sources.tsv")}))


if __name__=="__main__":
    run(sys.argv[1])
