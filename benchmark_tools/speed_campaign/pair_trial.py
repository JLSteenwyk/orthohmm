"""Paired native profile-alignment trials; compare all alignment bytes and scores."""
import argparse
import ctypes
import hashlib
import json
from pathlib import Path
import resource
import subprocess
import sys
from time import perf_counter, process_time

import numpy as np

from profile_cli import digest, pin_cores


def inputs(directory, count):
    from pssm_trial import select
    from orthohmm.phylogeny_pipeline import _read_fasta
    from orthohmm.search.msa_center_star import _encode_sequence
    from orthohmm.search.matrices import get_matrix
    rng = np.random.default_rng(8817)
    if directory:
        for path in select(directory, count):
            seqs = [_encode_sequence(s) for s in _read_fasta(path).values()]
            center = np.argsort([len(s) for s in seqs])[len(seqs)//2]
            pairs = [(i, center) for i in range(len(seqs)) if i != center]
            yield seqs, pairs, get_matrix("BLOSUM62"), -12, -3, 0
    else:
        for n, alphabet in ((32, 20), (78, 22), (129, 256)):
            seqs = [rng.integers(0, alphabet, size=i, dtype=np.uint8) for i in range(n)]
            pairs = [(i, j) for i in range(n) for j in range(n)]
            for band in (0, 1, 32):
                for lo, hi, opening, extension in ((-128, 128, -10, -1), (0, 1, 0, 0)):
                    yield seqs, pairs, rng.integers(lo, hi, (20, 20), dtype=np.int8), opening, extension, band
        seqs = [rng.integers(0, 20, size=n, dtype=np.uint8) for n in (127, 4097, 4096)]
        yield seqs, [(1, 2), (0, 1), (2, 0)], get_matrix("BLOSUM62"), -12, -3, 0


def measure(path, threads, directory, count):
    lib = ctypes.CDLL(str(path.resolve()))
    ptr, i32 = ctypes.c_void_p, ctypes.c_int32
    lib.batch_pair_align_c.argtypes = [ptr]*4 + [i32, i32, ptr, i32, i32] + [ptr]*3 + [i32, ptr]
    lib.batch_pair_align_c.restype = None
    lib.pair_align_set_num_threads(threads)
    h = hashlib.sha256()
    wall = cpu = 0.
    pairs_seen = cells = 0
    for seqs, pairs, matrix, opening, extension, band in inputs(directory, count):
        flat = np.concatenate(seqs).astype(np.uint8)
        lengths = np.array([len(s) for s in seqs], dtype=np.int32)
        offsets = lengths.cumsum(dtype=np.int64) - lengths
        matrix = np.ascontiguousarray(matrix, dtype=np.int8)
        pairs = np.asarray(pairs, dtype=np.int32)
        size = int(2 * lengths.max()) + 4
        a = np.full((len(pairs), size), 253, dtype=np.uint8)
        b = np.full_like(a, 254)
        lens = np.full(len(pairs), -1, dtype=np.int32)
        scores = np.empty_like(lens)
        args = (flat.ctypes.data, offsets.ctypes.data, lengths.ctypes.data, matrix.ctypes.data,
                opening, extension, pairs.ctypes.data, len(pairs), band, a.ctypes.data,
                b.ctypes.data, lens.ctypes.data, size, scores.ctypes.data)
        t, c = perf_counter(), process_time()
        lib.batch_pair_align_c(*args)
        cpu += process_time() - c
        wall += perf_counter() - t
        if not np.all((lens >= 0) & (lens <= size)):
            raise ValueError("Invalid output lengths")
        for array in (flat, lengths, matrix, pairs, a, b, lens, scores):
            h.update(array)
        pairs_seen += len(pairs)
        cells += int(np.prod(lengths[pairs].astype(np.int64), axis=1).sum())
    if not pairs_seen:
        raise ValueError("No pairs")
    print(json.dumps(dict(wall=wall, cpu=cpu, peak_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                          pairs=pairs_seen, nominal_cells=cells, identity=h.hexdigest())))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for key in ("ref", "cand", "out"):
        p.add_argument(key, type=Path)
    p.add_argument("--threads", type=int, default=1, choices=(1, 4))
    p.add_argument("--families", type=Path)
    p.add_argument("--count", type=int, default=60)
    p.add_argument("--portable", action="store_true")
    p.add_argument("--worker", choices=("ref", "cand"))
    args = p.parse_args()
    cpus = pin_cores(args.threads)
    if args.worker:
        measure(args.out / (args.worker+".so"), args.threads, args.families, args.count)
        return
    args.out.mkdir()
    flags = ["gcc", "-fPIC", "-shared", "-O3", "-fopenmp"]
    if not args.portable:
        flags.append("-march=native")
    for arm in ("ref", "cand"):
        subprocess.run([*flags, str(getattr(args, arm)), "-o", str(args.out/(arm+".so"))], check=True)
    identity = None
    with (args.out/"pairs.jsonl").open("x") as stream:
        for rep in range(4):
            row = dict(cpus=cpus, rep=rep, flags=flags, ref_sha=digest(args.ref), cand_sha=digest(args.cand))
            for arm in ("ref", "cand")[::(-1)**rep]:
                result = json.loads(subprocess.check_output([sys.executable, *sys.argv, "--worker", arm]))
                identity = identity or result["identity"]
                if result["identity"] != identity:
                    raise ValueError(f"Alignment or score mismatch in {arm} repeat {rep}")
                row[arm] = result
            print(json.dumps(row), file=stream, flush=True)
            print(rep, row["ref"]["pairs"], row["ref"]["cpu"], row["cand"]["cpu"], flush=True)


if __name__ == "__main__":
    main()
