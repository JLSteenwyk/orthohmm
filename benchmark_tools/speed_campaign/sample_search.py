"""Compare CPU stages on a cycle through the 12 development proteomes."""
import argparse
import json
from pathlib import Path

from orthohmm.search import engine
from candidate_ranks import sample_inputs
from profile_cli import digest, inputs, instrument, pin_cores


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("dest", type=Path)
    parser.add_argument("--count", type=int, default=240)
    args = parser.parse_args()
    cpus = pin_cores(4)
    source, files = inputs(args.archive, 12)
    names = sorted(files)
    pairs = [(a, names[(i+5) % 12]) for i, a in enumerate(names)]
    trace = args.dest / "trace"
    trace.mkdir(parents=True)
    instrument(trace)
    search = Path(engine.__file__).resolve().parent
    code = {name: digest(search/name) for name in
            ("engine.py", "csrc/hmm_viterbi.so", "csrc/kmer_prefilter.so")}
    for a, b in pairs:
        query, target = sample_inputs(source, a, b, args.count)
        if query.num_sequences != args.count or args.count < 1:
            raise ValueError("Invalid query count")
        result = engine.search_species_pair_indexed(
            query, target, "BLOSUM62", band_width=64, kmer_k=4,
            min_total_hits=4, max_candidates_per_query=100, n_threads=4)
        kept = engine._filter_significant_indexed(result, 1e-4)
        print(a, b, len(result.scores), len(kept.scores), flush=True)
    manifest = dict(pairs=pairs, count=args.count, inputs=files, cpus=cpus,
                    search=str(search), code=code)
    (args.dest/"manifest.json").write_text(json.dumps(manifest, indent=2)+"\n")


if __name__ == "__main__":
    main()
