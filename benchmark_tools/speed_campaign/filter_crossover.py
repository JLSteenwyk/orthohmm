"""Block-balanced filter-only CPU diagnostics across all OrthoBench inputs."""
import argparse
import hashlib
import json
from pathlib import Path
from statistics import median

import numpy as np

from prefilter_trial import (FILTER_OPTIONS, INDEX_OPTIONS, SpeciesSequences,
                             compile_lib, get_matrix, pf, trial)
from profile_cli import digest, inputs, pin_cores


def order(block):
    return [(block + j) % 4 for j in (0, 1, 3, 2)]


def batches(query, count, blocks):
    if count < 1 or blocks < 4 or blocks % 4 or count*blocks > query.num_sequences:
        raise ValueError("Require four balanced orders and distinct queries")
    ids = np.linspace(0, query.num_sequences-1, count*blocks, dtype=int)
    for i in range(blocks):
        sample = ids[i::blocks]
        yield SpeciesSequences(query.species_file, [query.ids[j] for j in sample],
                               query.flat_sequences, query.offsets[sample], query.lengths[sample])


def compare(libs, data, block, threads):
    times, expected = {}, None
    for arm in order(block):
        outputs, times[arm] = trial(libs[arm], *data, threads)
        if expected is None:
            expected = outputs
        else:
            for actual, ref in zip(outputs, expected, strict=True):
                np.testing.assert_array_equal(actual, ref)
    return dict(block=block, order=order(block), times=[times[i] for i in range(4)],
                candidates=len(expected[0]),
                hashes=[hashlib.sha256(x.tobytes()).hexdigest() for x in expected])


def summarize(rows):
    if not rows or len(rows) % 4 or [r["block"] for r in rows] != list(range(len(rows))):
        raise ValueError("Incomplete crossover")
    if any(r["order"] != order(r["block"]) or len(r["times"]) != 4 for r in rows):
        raise ValueError("Unbalanced crossover")
    results = []
    for arm in range(1, 4):
        ratios = [r["times"][arm]["cpu"]/r["times"][0]["cpu"] for r in rows]
        sums = [sum(r["times"][i]["cpu"] for r in rows) for i in (0, arm)]
        results.append(dict(paired_median=median(ratios), cpu_ratio=sums[1]/sums[0],
                            faster=sum(v < 1 for v in ratios)))
    return results


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("archive", type=Path)
    p.add_argument("dest", type=Path)
    p.add_argument("sources", nargs=4, type=Path, help="Control, then three distinct trials")
    p.add_argument("--threads", type=int, choices=(1, 4), default=1)
    p.add_argument("--blocks", type=int, default=8)
    p.add_argument("--count", type=int, default=96, help="Queries per block")
    p.add_argument("--reverse", action="store_true")
    args = p.parse_args()
    cpus = pin_cores(args.threads)
    source, files = inputs(args.archive, 12)
    names = sorted(files)
    hashes = [digest(s) for s in args.sources]
    if len(set(hashes)) != 4 or any(digest(source/name) != files[name] for name in names):
        raise ValueError("Expected distinct variants and verified inputs")
    args.dest.mkdir()
    libs = [compile_lib(s, args.dest/f"arm{i}.so") for i, s in enumerate(args.sources)]
    if not all(hasattr(lib, "batch_prefilter_indexed_c") for lib in libs):
        raise ValueError("Missing indexed prefilter")
    matrix = get_matrix("BLOSUM62")
    runs = []
    for j, name in enumerate(names):
        other = names[(j + (-5 if args.reverse else 5)) % len(names)]
        query = SpeciesSequences.from_fasta(str(source/name), name)
        target = SpeciesSequences.from_fasta(str(source/other), other)
        index = pf.prepare_kmer_index(target, **INDEX_OPTIONS, target_only=True)
        rows = [compare(libs, (batch, target, index, matrix), i, args.threads)
                for i, batch in enumerate(batches(query, args.count, args.blocks))]
        result = summarize(rows)
        print(name, [round(r["cpu_ratio"], 4) for r in result], flush=True)
        runs.append(dict(query=name, target=other, rows=rows, results=result))
    if hashes != [digest(s) for s in args.sources]:
        raise ValueError("Changed filter sources")
    with (args.dest/"report.json").open("x") as stream:
        json.dump(dict(cpus=cpus, inputs=files, hashes=hashes, runs=runs, settings=FILTER_OPTIONS,
                       count=args.count, blocks=args.blocks, reverse=args.reverse),
                  stream, allow_nan=False, indent=2)


if __name__ == "__main__":
    main()
