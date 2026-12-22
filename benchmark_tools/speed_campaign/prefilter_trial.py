"""Paired prefilter-only trials with the production query settings."""
import argparse
import ctypes
import json
from pathlib import Path
import subprocess
from time import perf_counter, process_time

import numpy as np

from orthohmm.search import prefilter as pf
from orthohmm.search.matrices import get_matrix
from orthohmm.search.sequences import SpeciesSequences
from profile_cli import digest, inputs, pin_cores


INDEX_OPTIONS = dict(k=4, use_reduced_alphabet=False)
FILTER_OPTIONS = dict(**INDEX_OPTIONS, min_total_hits=4, min_diag_hits=1,
                      diag_bin_width=10, max_candidates_per_query=100)


def compile_lib(source, dest, *, arch="native"):
    prototype, native = pf._load_c_prefilter()
    if not native:
        raise RuntimeError("Native argument definitions missing")
    subprocess.run(["gcc", "-O3", "-fopenmp", "-shared", "-fPIC", "-march="+arch,
                    str(source), "-o", str(dest)], check=True)
    lib = ctypes.CDLL(str(dest.resolve()))
    names = ["batch_prefilter_c", "prefilter_set_num_threads"]
    if hasattr(lib, "batch_prefilter_indexed_c"):
        names.append("batch_prefilter_indexed_c")
    for name in names:
        getattr(lib, name).argtypes = getattr(prototype, name).argtypes
        getattr(lib, name).restype = None
    return lib


def subset(query, count):
    indices = np.linspace(0, query.num_sequences-1, min(query.num_sequences, count), dtype=int)
    return SpeciesSequences(query.species_file, [query.ids[i] for i in indices],
                            query.flat_sequences, query.offsets[indices], query.lengths[indices])


def trial(lib, query, target, index, matrix, threads):
    pf._c_pf_lib = lib
    wall, cpu = perf_counter(), process_time()
    ids, offsets = pf.prefilter_candidates(
        query, target, **FILTER_OPTIONS,
        n_threads=threads, sub_matrix=matrix, prepared_index=index)
    return (ids, offsets), dict(wall=perf_counter()-wall, cpu=process_time()-cpu)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("archive", "reference", "candidate", "dest"):
        parser.add_argument(arg, type=Path)
    parser.add_argument("--count", type=int, default=256)
    parser.add_argument("--threads", type=int, default=1, choices=(1, 4))
    parser.add_argument("--reverse", action="store_true")
    parser.add_argument("--arch", choices=("native", "x86-64-v3"), default="native")
    args = parser.parse_args()
    cpus = pin_cores(args.threads)
    args.dest.mkdir()
    libs = {name: compile_lib(getattr(args, name), args.dest/(name+".so"), arch=args.arch)
            for name in ("reference", "candidate")}
    matrix = get_matrix("BLOSUM62")
    compact = all(hasattr(lib, "batch_prefilter_indexed_c") for lib in libs.values())
    print(json.dumps(dict(sources={k: digest(getattr(args, k)) for k in libs}, cpus=cpus,
                      settings=FILTER_OPTIONS, compact=compact, arch=args.arch)))
    for size in (3, 12):
        source, files = inputs(args.archive, size)
        a, b = sorted(files)[:2]
        if args.reverse:
            a, b = b, a
        query = subset(SpeciesSequences.from_fasta(str(source/a), a), args.count)
        target = SpeciesSequences.from_fasta(str(source/b), b)
        index = pf.prepare_kmer_index(target, **INDEX_OPTIONS, target_only=compact)
        reference, _ = trial(libs["reference"], query, target, index, matrix, 1)
        if not len(reference[0]):
            raise ValueError("No candidates")
        for i in range(4):
            row = dict(query=a, target=b, nq=query.num_sequences, nt=target.num_sequences,
                       hits=len(reference[0]), replicate=i, size=size)
            for name in list(libs)[::(-1)**i]:
                result, row[name] = trial(libs[name], query, target, index, matrix, args.threads)
                for actual, expected in zip(result, reference):
                    np.testing.assert_array_equal(actual, expected)
            print(json.dumps(row), flush=True)


if __name__ == "__main__":
    main()
