"""Compare production prefilter builds, including target index construction."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import resource
import subprocess
import sys
import time

from prefilter_trial import FILTER_OPTIONS, INDEX_OPTIONS, subset, pf, get_matrix, SpeciesSequences
from profile_cli import digest, inputs, pin_cores


def measure(args):
    source, files = inputs(args.archive, args.size)
    a, b = sorted(files)[:2]
    if args.reverse:
        a, b = b, a
    query = subset(SpeciesSequences.from_fasta(str(source/a), a), args.count)
    target = SpeciesSequences.from_fasta(str(source/b), b)
    module = Path(pf.__file__).resolve()
    if not module.is_relative_to(getattr(args, args.worker).resolve()):
        raise ValueError("Imported wrong build")
    library, ok = pf._load_c_prefilter()
    if not ok:
        raise RuntimeError("Native prefilter is required for this comparison")
    compact = args.worker == "candidate"
    options = dict(INDEX_OPTIONS)
    if compact:
        options["target_only"] = True
    matrix = get_matrix("BLOSUM62")
    # Exclude JIT initialization for both arms, but time the full index build.
    pf.prepare_kmer_index(subset(target, 2), **options)
    start, cpu = time.monotonic(), time.process_time()
    index = pf.prepare_kmer_index(target, **options)
    built = time.monotonic()
    ids, offsets = pf.prefilter_candidates(
        query, target, **FILTER_OPTIONS,
        n_threads=args.threads, sub_matrix=matrix, prepared_index=index)
    elapsed, cpu = time.monotonic()-start, time.process_time()-cpu
    if not len(ids) or index.kmer_entries.itemsize != (2 if compact else 8):
        raise RuntimeError("Empty results or unexpected posting width")
    print(json.dumps(dict(query=a, target=b, hits=len(ids), postings=index.kmer_entries.nbytes,
        query_count=query.num_sequences, target_count=target.num_sequences,
        cpu=cpu, wall=elapsed, build=built-start, peak_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        module=digest(module), native=digest(Path(library._name)),
        ids=hashlib.sha256(ids.tobytes()).hexdigest(), offsets=hashlib.sha256(offsets.tobytes()).hexdigest())))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("archive", "reference", "candidate", "out"):
        parser.add_argument(arg, type=Path)
    parser.add_argument("--count", type=int, default=480)
    parser.add_argument("--threads", type=int, default=4, choices=(1, 4))
    parser.add_argument("--reverse", action="store_true")
    parser.add_argument("--worker", choices=("candidate", "reference"))
    parser.add_argument("--size", type=int, choices=(3, 12))
    parser.add_argument("--bacteria", action="store_true")
    args = parser.parse_args()
    cpus = pin_cores(args.threads)
    if args.worker:
        measure(args)
        return
    args.out.mkdir()
    with (args.out/"pairs.jsonl").open("x") as stream:
        for size in ((3,) if args.bacteria else (3, 12)):
            expected = None
            for i in range(4):
                row = dict(cpus=cpus, replicate=i, size=size, settings=FILTER_OPTIONS)
                for arm in ("reference", "candidate")[::(-1)**i]:
                    cmd = [sys.executable, *sys.argv, "--worker", arm, "--size", str(size)]
                    env = dict(os.environ, PYTHONPATH=str(getattr(args, arm).resolve()))
                    result = json.loads(subprocess.check_output(cmd, env=env, text=True))
                    identity = tuple(result[k] for k in ("query","target","hits","ids","offsets"))
                    if expected is None:
                        expected = identity
                    if expected != identity:
                        raise ValueError("Ordered candidates differ")
                    row[arm] = result
                print(json.dumps(row), file=stream, flush=True)
                print(size, i, row["reference"]["wall"], row["candidate"]["wall"], flush=True)


if __name__ == "__main__":
    main()
