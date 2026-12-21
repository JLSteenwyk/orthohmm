"""Single-worker diagnostic probes for the native prefilter; no production changes."""
import argparse
import ctypes
import json
from pathlib import Path

import numpy as np

from prefilter_trial import (FILTER_OPTIONS, INDEX_OPTIONS, compile_lib, subset, trial, pf,
                             get_matrix, SpeciesSequences)
from profile_cli import digest, inputs, pin_cores


def instrument(source):
    probes = [
        ("/* Phase A: k-mer counting */", "double t0 = omp_get_wtime();"),
        ("/* Collect Phase A survivors */", "double t1 = omp_get_wtime();"),
        ("int32_t used = 0;", "double t2 = omp_get_wtime();"),
        ("qsort(ext_packed,", "double t3 = omp_get_wtime();"),
        ("free(ext_packed);", """
        double t4 = omp_get_wtime();
        profile[0] += t1-t0;
        profile[1] += t2-t1;
        profile[2] += t3-t2;
        profile[3] += t4-t3;
        profile[4] += topk;
        profile[5]++;
        """),
    ]
    for anchor, code in probes:
        if source.count(anchor) != 1:
            raise ValueError(f"Unrecognized source: {anchor}")
        source = source.replace(anchor, code+"\n    "+anchor)
    return "double profile[6];\n"+source


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("archive", "reference", "dest"):
        parser.add_argument(arg, type=Path)
    args = parser.parse_args()
    cpu = pin_cores(1)
    args.dest.mkdir()
    code = args.dest/"instrumented.c"
    code.write_text(instrument(args.reference.read_text()))
    ref = compile_lib(args.reference, args.dest/"ref.so")
    probe = compile_lib(code, args.dest/"diagnostic.so")
    values = (ctypes.c_double*6).in_dll(probe, "profile")
    matrix = get_matrix("BLOSUM62")
    for size in (3, 12):
        source, files = inputs(args.archive, size)
        one, two = sorted(files)[:2]
        for a, b in ((one, two), (two, one)):
            query = subset(SpeciesSequences.from_fasta(str(source/a), a), 480)
            target = SpeciesSequences.from_fasta(str(source/b), b)
            compact = hasattr(ref, "batch_prefilter_indexed_c")
            index = pf.prepare_kmer_index(target, **INDEX_OPTIONS, target_only=compact)
            expected, _ = trial(ref, query, target, index, matrix, 1)
            values[:] = [0]*6
            actual, times = trial(probe, query, target, index, matrix, 1)
            for left, right in zip(expected, actual):
                np.testing.assert_array_equal(left, right)
            data = dict(zip(("count", "cutoff", "extension_heap", "sort", "extensions",
                             "passing_queries"), values))
            print(json.dumps(dict(source=digest(args.reference), cores=cpu, query=a, target=b,
                                  size=size, sampled=query.num_sequences, settings=FILTER_OPTIONS,
                                  compact=compact, **times, **data)), flush=True)


if __name__ == "__main__":
    main()
