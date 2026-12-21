"""Trace true-pair coverage through existing canonical development cases."""
import argparse
import hashlib
import itertools
import json
from pathlib import Path

import numpy as np
import orthohmm
from orthohmm.orthohmm import _collect_search_hit_arrays
from orthohmm.search.engine import IndexedSearchResults, search_species_pair_indexed
from orthohmm.search.sequences import SpeciesSequences

from benchmark_tools.simulation_conditions import canonical_pairs
from compare_profiles import read
from panel_check import canonical, read_groups
from profile_cli import digest, evidence, pin_cores
from simulation_audit import read_case
from simulation_screen import METHOD, cases, files_in, load_predictions, prepare


SETTINGS = dict(search_result_order="canonical", search_candidate_policy="single",
                substitution_matrix="BLOSUM62", search_kmer_k=4,
                search_min_total_hits=4, search_max_candidates_per_query=100,
                evalue_threshold=1e-4)


def key(a, b):
    return (a, b) if a < b else (b, a)


def replay(run, owners):
    metrics = read(run/"metrics.json")
    if any(metrics["metadata"][k] != v for k, v in SETTINGS.items()):
        raise ValueError("Changed search settings")
    cp = run/"out/orthohmm_working_res/high_sensitivity_checkpoint"
    meta = read(cp/"manifest.json")
    if not meta["complete"] or any(digest(cp/k) != v["sha256"] for k,v in meta["files"].items()):
        raise ValueError("Incomplete or changed checkpoint")
    names = (cp/"gene_names.txt").read_text().splitlines()
    if len(names) != len(owners) or set(names) != set(owners):
        raise ValueError("Different gene inventory")
    seqs = {p.name:SpeciesSequences.from_fasta(str(p), p.name)
            for p in sorted((run/"input").iterdir())}
    results = {}
    searched = set()
    for q,t in itertools.product(seqs, repeat=2):
        result = search_species_pair_indexed(seqs[q], seqs[t], "BLOSUM62",
                    band_width=64, kmer_k=4, min_total_hits=4,
                    max_candidates_per_query=100, n_threads=1)
        results[q,t] = result
        if q != t:
            searched.update(key(seqs[q].ids[i], seqs[t].ids[j])
                            for i,j in zip(result.query_indices, result.target_indices))
    if sum(len(r.scores) for r in results.values()) != metrics["counts"]["search_candidates"]:
        raise ValueError("Search count changed")
    search = IndexedSearchResults(results, {p:s.ids for p,s in seqs.items()})
    arrays = _collect_search_hit_arrays(search, 1e-4, {g:i for i,g in enumerate(names)},
                                        result_order="canonical")
    for label, observed in zip(("queries","targets","scores"), arrays):
        expected = np.load(cp/f"hit_{label}.npy", allow_pickle=False)
        if (expected.dtype != observed.dtype or expected.shape != observed.shape
                or expected.tobytes() != observed.tobytes()):
            raise ValueError("Significant hit checkpoint mismatch: "+label)
    hits = {key(names[i], names[j]) for i,j in zip(*arrays[:2]) if owners[names[i]] != owners[names[j]]}
    rows = [(q,t,evidence(r)) for (q,t),r in results.items()]
    fingerprint = hashlib.sha256(json.dumps(rows, sort_keys=True).encode()).hexdigest()
    return searched, hits, fingerprint


def routes(truth, searched, hits, groups, predictions):
    # A direct search hit is not required for co-membership or a final call.
    family = {g:i for i,group in enumerate(groups) for g in group}
    together = {p for p in truth if family[p[0]] == family[p[1]]}
    if not hits <= searched:
        raise ValueError("Unsearched hit")
    report = dict(truth=len(truth), searched=len(truth & searched), hits=len(truth & hits),
                  together=len(together))
    if predictions is None:
        return report
    if any(family[a] != family[b] for a,b in predictions):
        raise ValueError("Cross-family ortholog prediction")
    recovered = truth & predictions
    separate = truth - together
    report.update(tp=len(recovered), fp=len(predictions-truth), fn=len(truth-predictions),
                  indirect_tp=len(recovered-hits), no_candidate=len(separate-searched),
                  nonsignificant=len((separate & searched)-hits),
                  direct_hit=len(separate & hits), within_family=len(together-recovered))
    return report


def trace(root, index, row, prepared):
    name, truth, _, owners, species = prepared
    case = root/name
    record = read_case(case, index, row, prepared, legacy=True)["arms"]["original"]
    run = case/"original"
    searched, hits, fingerprint = replay(run, owners)
    work = run/"out/orthohmm_working_res"
    groups = read_groups(work/"phylogeny_candidate_superfamilies.txt", False)
    for arm in ("exact", "famsa"):
        if groups != read_groups(case/arm/"out/orthohmm_working_res/phylogeny_candidate_superfamilies.txt", False):
            raise ValueError("Different candidate families")
    groups = canonical(groups, owners)
    expected, duplicates = canonical_pairs(truth["ortholog_pairs"], owners)
    if duplicates:
        raise ValueError("Duplicate truth")
    predictions = None
    if record["status"] == "complete":
        predicted, _ = load_predictions(METHOD, run/"out", owners, species)
        predictions, duplicates = canonical_pairs(predicted, owners)
        if duplicates:
            raise ValueError("Duplicate predictions")
    data = routes(expected, searched, hits, groups, predictions)
    if predictions is not None and any(data[k] != record["score"][k] for k in ("tp","fp","fn")):
        raise ValueError("Different pair score")
    return dict(index=index, condition=row["condition"], seed=row["seed"], status=record["status"],
                candidate_sha256=fingerprint, **data)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("archive", type=Path)
    p.add_argument("previous", type=Path)
    p.add_argument("out", type=Path)
    args = p.parse_args()
    pin_cores(1)
    rows = cases(args.archive)
    package = Path(orthohmm.__file__).resolve().parent
    with args.out.open("x") as out:
        print(json.dumps(dict(build=files_in(package), cases=len(rows))), file=out, flush=True)
        for i,row in enumerate(rows):
            data = trace(args.previous, i, row, prepare(args.archive, row))
            print(json.dumps(data), file=out, flush=True)


if __name__ == "__main__":
    main()
