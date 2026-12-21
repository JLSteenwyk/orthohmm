"""Count prefilter work and true-pair exposure, not downstream accuracy."""
import argparse
import csv
import itertools
import json
from pathlib import Path

from benchmark_tools.simulation_conditions import canonical_pairs
from compare_profiles import read
from orthohmm.search import prefilter as pf
from orthohmm.search.matrices import get_matrix
from orthohmm.search.sequences import SpeciesSequences
from profile_cli import pin_cores
from simulation_routes import key
from simulation_screen import cases, prepare


def measure(records, truth):
    matrix = get_matrix("BLOSUM62")
    databases = [SpeciesSequences.from_fasta(r["absolute_path"], Path(r["path"]).name)
                 for r in records]
    indices = [pf.prepare_kmer_index(s, k=4, use_reduced_alphabet=False, target_only=True)
               for s in databases]
    policies = ("current", "half", "uncapped", "one")
    pairs = {p:set() for p in policies}
    counts = {p:0 for p in policies}
    for q,t in itertools.product(range(len(records)), repeat=2):
        query, target = databases[q], databases[t]
        unlimited = target.num_sequences
        if unlimited > 5000:
            raise ValueError("Cannot ignore the phase-A cap")
        for policy, threshold, cap in (("current",4,100), ("half",4,50),
                                       ("uncapped",4,unlimited), ("one",1,unlimited)):
            ids, offsets = pf.prefilter_candidates(query, target, k=4, use_reduced_alphabet=False,
                min_total_hits=threshold, min_diag_hits=1, max_candidates_per_query=cap,
                n_threads=1, sub_matrix=matrix, prepared_index=indices[t])
            counts[policy] += len(ids)
            if q != t:
                for i,g in enumerate(query.ids):
                    for j in ids[offsets[i]:offsets[i+1]]:
                        pair = key(g, target.ids[j])
                        if pair in truth:
                            pairs[policy].add(pair)
    if not (pairs["half"] <= pairs["current"] <= pairs["uncapped"] <= pairs["one"]):
        raise ValueError("Unexpected reversal in candidate inclusion")
    return {**{k+"_work":v for k,v in counts.items()},
            **{k+"_truth":len(v) for k,v in pairs.items()}}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("archive", type=Path)
    p.add_argument("previous", type=Path)
    p.add_argument("replay", type=Path)
    p.add_argument("table", type=Path)
    args = p.parse_args()
    pin_cores(1)
    if not pf.is_c_prefilter_available():
        raise RuntimeError("Expected production native prefilter")
    rows = cases(args.archive)
    with args.replay.open() as f:
        meta = json.loads(next(f))
        prior = [json.loads(line) for line in f]
    if len(prior) != len(rows) or meta["cases"] != len(rows):
        raise ValueError("Incomplete replay")
    with args.table.open("x", newline="") as f:
        for i, row in enumerate(rows):
            name, truth, records, owners, _ = prepare(args.archive, row)
            expected, duplicate = canonical_pairs(truth["ortholog_pairs"], owners)
            data = measure(records, expected)
            metrics = read(args.previous/name/"original/metrics.json")
            if (duplicate or prior[i]["index"] != i or prior[i]["truth"] != len(expected)
                    or data["current_truth"] != prior[i]["searched"]
                    or data["current_work"] != metrics["counts"]["search_candidates"]):
                raise ValueError("Production exposure mismatch")
            result = dict(index=i, condition=row["condition"], seed=row["seed"],
                          status=prior[i]["status"], truth=len(expected), **data)
            if not i:
                writer = csv.DictWriter(f, fieldnames=result, delimiter="\t", lineterminator="\n")
                writer.writeheader()
            writer.writerow(result)
            f.flush()


if __name__ == "__main__":
    main()
