"""Convert and assess Broccoli or Hieranoid 2 on the frozen corrected QfO panel."""

import argparse
from collections import Counter
import csv
from hashlib import sha256
from itertools import product
import json
import os
from pathlib import Path
import subprocess

from Bio import Phylo

from benchmark_tools.admit_qfo_recovered_assessment import validate_trace
from benchmark_tools.fastoma_to_pairwise import input_owners
from benchmark_tools.hieranoid_benchmark_outputs import group_rows
from benchmark_tools.orthofinder_to_pairwise import _accession
from benchmark_tools.prepare_ob_candidate_neighborhood import check, record
from benchmark_tools.prepare_qfo_corrected_comparator_pairs import ENV_SHA
from benchmark_tools.qfo_filter_pairs import filter_pairs, load_mapping
from benchmark_tools.run_qfo_recovered_assessment import command_for, environment_records
from benchmark_tools.run_simulation_methods import read_frozen
from benchmark_tools.validate_qfo_native_assessment import validate_directory


def broccoli_pairs(path, owners):
    with path.open() as stream:
        for number, line in enumerate(stream, 1):
            fields = line.rstrip("\r\n").split("\t")
            if len(fields) != 2 or any(not field or len(field.split()) != 1 for field in fields):
                raise ValueError(f"Malformed native Broccoli pair at {path}:{number}")
            a, b = map(_accession, fields)
            if a not in owners or b not in owners or owners[a] == owners[b]:
                raise ValueError(f"Foreign ID or same-species Broccoli relation at {path}:{number}")
            yield tuple(sorted((a, b)))


def hieranoid_lca_pairs(tree, nodes, owners):
    """Emit only pairs crossing the two daughter clades of each native node."""
    for node in tree.get_nonterminals():
        left, right = ({leaf.name for leaf in c.get_terminals()} for c in node.clades)
        path = nodes / node.name / f"{node.name}.expandedGroups.txt"
        for _, members in group_rows(path, owners, left | right):
            a = [owners[m][1] for m in members if owners[m][0] in left]
            b = [owners[m][1] for m in members if owners[m][0] in right]
            yield from (tuple(sorted(pair)) for pair in product(a, b))


def hieranoid_owners(path, expected):
    result = {}
    used = set()
    with path.open(newline="") as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            accession, species = _accession(row["original_id"]), row["species"]
            if expected.get(accession) != species or accession in used or row["staged_id"] in result:
                raise ValueError("Wrong or duplicate Hieranoid protein ID mapping")
            used.add(accession)
            result[row["staged_id"]] = species, accession
    if used != expected.keys():
        raise ValueError("Hieranoid ID mapping differs from the full corrected universe")
    return result


def pair_coverage(path, owners, expected_pairs):
    """Audit the final deduplicated submission, not a raw native pair list."""
    proteins = set()
    species_pairs = Counter()
    previous = None
    with path.open() as stream:
        for line in stream:
            a, b = line.rstrip("\n").split("\t")
            pair = (a, b)
            if a >= b or (previous is not None and pair <= previous):
                raise ValueError("QfO submission is not sorted, canonical, and unique")
            left, right = owners[a], owners[b]
            if left == right:
                raise ValueError("QfO submission contains a within-species pair")
            proteins.update(pair)
            species_pairs[tuple(sorted((left, right)))] += 1
            previous = pair
    if sum(species_pairs.values()) != expected_pairs:
        raise ValueError("Coverage inventory differs from mapped pair accounting")
    total = Counter(owners.values())
    covered = Counter(owners[protein] for protein in proteins)
    return dict(input_proteins=len(owners), covered_proteins=len(proteins),
                input_species=len(total), covered_species=len(covered),
                possible_species_pairs=len(total) * (len(total) - 1) // 2,
                covered_species_pairs=len(species_pairs),
                species_proteins=[dict(species=key, total=total[key], covered=covered[key])
                                  for key in sorted(total)],
                species_pair_counts=[dict(species=list(key), pairs=species_pairs[key])
                                     for key in sorted(species_pairs)])


def convert(method, native, output, owners, mapping_path):
    if method == "broccoli":
        source = native / "dir_step4/orthologous_pairs.txt"
        pairs = broccoli_pairs(source, owners)
        sources = [record(source)]
    else:
        guide, ids = native / "guide.nwk", native / "protein_ids.tsv"
        tree = Phylo.read(guide, "newick")
        if Counter(leaf.name for leaf in tree.get_terminals()) != Counter(set(owners.values())):
            raise ValueError("Hieranoid guide differs from the corrected species set")
        nodes = native / "native/mkad/nodes"
        pairs = hieranoid_lca_pairs(tree, nodes, hieranoid_owners(ids, owners))
        sources = [record(guide), record(ids), record(native / "output-validation.tsv")]
        sources.extend(record(nodes / n.name / f"{n.name}.expandedGroups.txt")
                       for n in tree.get_nonterminals())
    raw, unique, filtered = (output / p for p in ("native.tsv", "unique.tsv", "pairs.qfo.tsv"))
    count = 0
    with raw.open("x") as stream:
        for a, b in pairs:
            stream.write(f"{a}\t{b}\n")
            count += 1
    with unique.open("x") as stream:
        subprocess.run(["sort", "-u", "-T", str(output), str(raw)], check=True, stdout=stream,
                       env={**os.environ, "LC_ALL": "C"})
    total, retained = filter_pairs(unique, filtered, load_mapping(mapping_path))
    if not 0 < retained == total <= count:
        raise ValueError(f"Empty output, unexpected mapping loss, or inconsistent counts: {count}, {total}, {retained}")
    coverage = pair_coverage(filtered, owners, retained)
    for source in sources:
        check(source)
    return dict(filtered_pairs=record(filtered), native_sources=sources, raw_pairs=count,
                unique_pairs=total, duplicate_pairs=count - total, mapped_pairs=retained,
                coverage=coverage)


def qfo_inputs(repo):
    root = repo / "benchmarks/work/qfo_corrected_inputs_20260918"
    receipt = root / "staging_manifest.json"
    files = json.loads(receipt.read_text())["input_fastas"]
    paths = sorted(Path(row["path"]) for row in files)
    if len(files) != 78 or paths != sorted(root.glob("*.fasta")):
        raise ValueError("Changed corrected QfO input inventory")
    for item in files:
        check(item)
    owners = input_owners(paths)
    if len(owners) != 984137:
        raise ValueError("Changed corrected QfO sequence count")
    return owners, files


def save(path, value):
    with path.open("x") as stream:
        json.dump(value, stream, indent=2, sort_keys=True)
        stream.write("\n")


def assess(repo, method, native, output):
    manifest_path = repo / "benchmark_tools/results/qfo_assessment_environment_20260917.json"
    manifest = read_frozen(manifest_path, ENV_SHA)
    checked = environment_records(manifest)
    mapping, = [r for r in manifest["reference_files"] if Path(r["path"]).name == "mapping.json.gz"]
    for item in checked:
        check(item)
    owners, inputs = qfo_inputs(repo)
    native_hashes = native / "input.sha256"
    staged = [(row.split()[0], Path(row.split()[1]).name)
              for row in native_hashes.read_text().splitlines()]
    if sorted(staged) != sorted((r["sha256"], Path(r["path"]).name) for r in inputs):
        raise ValueError("Native QfO run does not match the corrected input manifest")
    run_id = sha256(str(output).encode()).hexdigest()[:8]
    work = repo / "qfo_benchmark/w" / f"nm_{run_id}"
    results = output / "assessment"
    if work.exists():
        raise FileExistsError(work)
    output.mkdir()
    stage = convert(method, native, output, owners, Path(mapping["path"]))
    stage["native_sources"].append(record(native_hashes))
    stage["participant"] = f"matched_2020_{method}"
    command = command_for(repo, stage, manifest, work, results)
    source = record(Path(__file__))
    report = dict(method=method, inputs=inputs, stage=stage, command=command, source=source,
                  environment=record(manifest_path), job_id=os.environ.get("SLURM_JOB_ID"))
    save(output / "preflight.json", report)
    env = {**os.environ, **manifest["environment_overrides"],
           "NXF_SINGULARITY_CACHEDIR": str(repo / "qfo_benchmark/scoring/container_cache")}
    with (output / "scoring.log").open("x") as log:
        subprocess.run(command, cwd=output, env=env, check=True, stdout=log, stderr=subprocess.STDOUT)
    trace, = (results / "stats").glob("trace_*.txt")
    tasks = validate_trace(trace.read_text())
    assessment, paths = validate_directory(results, stage["participant"],
                                            Path(manifest["pipeline"]) / "reference_data")
    for item in [source, *inputs, *checked, stage["filtered_pairs"], *stage["native_sources"]]:
        check(item)
    save(output / "scores.json", dict(**report, assessment=assessment, native_tasks=tasks,
                                       metric_files=[record(p) for p in paths]))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("method", choices=("broccoli", "hieranoid"))
    parser.add_argument("native", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    assess(Path(__file__).resolve().parents[1], args.method, args.native.resolve(), args.output.resolve())
