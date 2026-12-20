"""Recover the Fig. 1 family and Fig. 2 scoring example from the OrthoBench runs."""

import argparse
import csv
from hashlib import sha256
import json
from itertools import combinations
from pathlib import Path
import re

from Bio import Phylo
from Bio.SeqIO.FastaIO import SimpleFastaParser

from benchmark_tools.normalize_three_kingdoms_orthogroups import iter_root_hogs
from benchmark_tools.orthobench_stage_diagnostics import read_clusters
from benchmark_tools.prepare_ob_candidate_neighborhood import check


FAMILY = "Family0022538"
SEQ = Path(
    "benchmarks/results/production_high_sensitivity_replay_profiles_seed4_committed_20260828/orthogroups_profiles_refined.txt"
)
PHY = Path("benchmarks/results/production_phylogeny_satellite_v2_orthobench_20260902/orthohmm_phylogeny")
PANEL = Path("benchmarks/work/nature_methods_panel_20261201")
REF = Path("benchmark_tools/results/orthobench_paired_uncertainty_20260916.json")
REGISTER = Path("benchmark_tools/results/all_benchmark_metadata_integrated_20261004_v3/register.json")


def reference_example():
    refs = json.loads(REF.read_text())["inputs"]
    target = "RefOG049.txt"
    (entry,) = (s for s in refs["references"] if Path(s["path"]).name == target)
    check(entry)
    assert not any(Path(s["path"]).name == target for s in refs["uncertain"])
    genes = set(Path(entry["path"]).read_text().split())
    expected = set(combinations(sorted(genes), 2))
    assert len(expected) == 45
    example = {
        "reference": target[:-4],
        "members": sorted(genes),
        "pairs": len(expected),
        "reference_sha256": entry["sha256"],
        "methods": {},
    }
    runs = json.loads(REGISTER.read_text())["rows"]
    for label, key in (
        ("OrthoHMM2-Phy", "orthohmm_phylogeny_satellite_v2"),
        ("OrthoFinder-Phy", "orthofinder_3_1_5_full"),
    ):
        (run,) = (r for r in runs if r["key"] == key and r["dataset"] == "OrthoBench")
        prediction = run["output_records"][0]
        check(prediction)
        path = Path(prediction["path"])
        if key.startswith("orthohmm"):
            groups = (set(group) for _, group in iter_root_hogs(path))
        else:
            groups = read_clusters(path)
        selected = sorted((sorted(g) for g in groups if genes & g), key=len, reverse=True)
        observed = {pair for g in selected for pair in combinations(g, 2) if genes.intersection(pair)}
        example["methods"][label] = {
            "groups": selected,
            "recovered": len(observed & expected),
            "extra": len(observed - expected),
            "missed": len(expected - observed),
            "source_sha256": prediction["sha256"],
        }
    return example


def rows(path):
    with path.open() as stream:
        yield from csv.DictReader(stream, delimiter="\t")


def extract():
    hashes = {}

    def source(path):
        hashes[str(path)] = sha256(path.read_bytes()).hexdigest()
        return path

    checkpoint = json.loads(source(PHY / f"checkpoints/{FAMILY}.json").read_text())
    genes = set(checkpoint["genes"])
    assert len(genes) == 4 and checkpoint["status"] == "complete"
    with source(SEQ).open() as stream:
        ((seq_line, seq_members),) = [
            (n, members) for n, line in enumerate(stream, 1) if (members := set(line.split())) & genes
        ]
    assert seq_members == genes
    hogs = {
        d["root_hog"]: set(d["genes"].split(","))
        for d in rows(source(PHY / "orthohmm_root_hogs.tsv"))
        if d["source_family"] == FAMILY
    }
    tree_file = source(PHY / f"gene_trees/{FAMILY}.reconciled.nwk")
    assert hashes[str(tree_file)] == checkpoint["annotated_tree_sha256"]
    root = Phylo.read(tree_file, "newick").root
    assert "|D@" in root.name and len(root.clades) == 2
    pairs = []
    for child in root.clades:
        tips = [tip.name for tip in child.get_terminals()]
        assert "|S@" in child.name and len(tips) == 2
        (hog,) = [name for name, members in hogs.items() if members == set(tips)]
        pairs.append({"root_group": hog, "proteins": tips})
    native = [
        r
        for r in rows(source(PHY / "orthohmm_pairwise_orthologs_confidence.tsv"))
        if {r["gene_a"], r["gene_b"]} & genes
    ]
    assert len(native) == len(hogs) == 2 and all(r["confidence"] == "high" for r in native)
    assert {frozenset([r["gene_a"], r["gene_b"]]) for r in native} == {
        frozenset(group) for group in hogs.values()
    }

    # Match anonymized alignment rows by the complete ungapped sequence, not file order.
    with source(PHY / f"alignments/{FAMILY}.faa").open() as stream:
        alignment = {s.replace("-", ""): s for _, s in SimpleFastaParser(stream)}
    assert len(alignment) == 4
    (width,) = {len(s) for s in alignment.values()}
    manifest = source(PANEL / "orthobench.input.sha256")
    proteins = {}
    for line in manifest.read_text().splitlines():
        digest, filename = line.split()
        if not filename.startswith(("Ciona_", "Caenorhabditis_")):
            continue
        path = source(PANEL / "broccoli-orthobench-ob12/input" / filename)
        assert hashes[str(path)] == digest
        with path.open() as stream:
            for header, seq in SimpleFastaParser(stream):
                gene = header.split()[0]
                if gene in genes:
                    aligned = alignment.pop(seq)
                    proteins[gene] = {
                        "taxon": filename.split(".")[0].replace("_", " "),
                        "length": len(seq),
                        "aligned_intervals": [list(m.span()) for m in re.finditer("[^-]+", aligned)],
                    }
    assert not alignment and proteins.keys() == genes
    taxa = ["Ciona intestinalis", "Caenorhabditis elegans"]
    for index, pair in enumerate(pairs, 1):
        assert [proteins[g]["taxon"] for g in pair["proteins"]] == taxa
        for gene, tag in zip(pair["proteins"], ("C", "E"), strict=True):
            proteins[gene]["label"] = f"{tag}{index}"

    references = json.loads(source(REF).read_text())["inputs"]["references"]
    assert len(references) == 70
    for entry in references:
        check(entry)
        assert genes.isdisjoint(Path(entry["path"]).read_text().split())
    return {
        "family": FAMILY,
        "sequence_group_line": seq_line,
        "proteins": proteins,
        "alignment_columns": width,
        "intervals": "zero-based, end-exclusive",
        "root_event": "duplication",
        "children": "speciations",
        "pairs": pairs,
        "scored_reference_members": 0,
        "source_sha256": hashes,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--reference", action="store_true", help="Extract the scored Fig. 2 example")
    args = parser.parse_args()
    example = reference_example() if args.reference else extract()
    with args.output.open("x") as stream:
        json.dump(example, stream, indent=2, sort_keys=True)
        stream.write("\n")
