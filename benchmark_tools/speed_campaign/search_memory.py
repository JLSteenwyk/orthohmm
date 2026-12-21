"""Measure one complete directed species comparison in a fresh process."""
import argparse
import json
from pathlib import Path
import resource
from time import perf_counter, process_time

import numpy as np
from orthohmm.search import engine
from profile_cli import digest, evidence, inputs, pin_cores


def prefix(database, limit):
    count = min(limit, database.num_sequences)
    if count < 1:
        raise ValueError("Missing query sequences")
    end = int(database.offsets[count-1] + database.lengths[count-1])
    return engine.SpeciesSequences(database.species_file, database.ids[:count],
                                   database.flat_sequences[:end], database.offsets[:count],
                                   database.lengths[:count])


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("archive", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--reference", type=Path)
    p.add_argument("--reverse", action="store_true")
    p.add_argument("--limit", type=int, default=4000)
    p.add_argument("--block-factor", type=int, choices=(1, 2, 4), default=1)
    args = p.parse_args()
    cpus = pin_cores(4)
    if not engine.is_c_available() or engine.is_cuda_available():
        raise RuntimeError("Expected CPU kernels")
    if args.block_factor != 1:
        engine._BLOCK_RESIDUES *= args.block_factor
        engine._BLOCK_PAIRS *= args.block_factor
    source, names = inputs(args.archive, 12)
    a, b = sorted(names)[:2]
    if args.reverse:
        a, b = b, a
    query = prefix(engine.SpeciesSequences.from_fasta(str(source/a), a), args.limit)
    target = engine.SpeciesSequences.from_fasta(str(source/b), b)
    # Exclude one-time JIT initialization from stage timings in both processes.
    dummy = np.ones(4, dtype=np.int32)
    engine.batch_estimate_evalues(dummy, dummy, 100, 0.1, 0.2)
    before = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    t, cpu = perf_counter(), process_time()
    result = engine.search_species_pair_indexed(query, target, "BLOSUM62",
                                                max_candidates_per_query=100, n_threads=4)
    wall, used = perf_counter()-t, process_time()-cpu
    peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    identity = dict(query=a, target=b, sources=[names[a], names[b]], count=query.num_sequences,
                    residues=len(query.flat_sequences), pairs=result.candidate_count,
                    outputs=evidence(result))
    if args.reference and json.loads(args.reference.read_text())["identity"] != identity:
        raise ValueError("Unequal inputs or full candidate scores")
    report = dict(identity=identity, engine=digest(Path(engine.__file__)), cpus=cpus,
                  block_factor=args.block_factor,
                  wall=wall, cpu=used, before_kib=before, peak_kib=peak)
    with args.output.open("x") as f:
        json.dump(report, f)
    print(json.dumps(report))


if __name__ == "__main__":
    main()
