"""Measure sequence decoding inside complete expansion worker tasks."""
import argparse
import importlib.util
import json
from pathlib import Path
import resource
import sys
from time import process_time

from orthohmm.phylogeny_pipeline import _read_fasta
from orthohmm.search import profile_expansion as ref
from orthohmm.search.sequences import encode_sequence
from profile_cli import digest, pin_cores
from pssm_trial import compare, select


def measure(module, task):
    original = module._decode_sequence
    decoded = []
    elapsed = 0.

    def probe(sequence):
        nonlocal elapsed
        start = process_time()
        value = original(sequence)
        elapsed += process_time() - start
        decoded.append(value)
        return value

    module._decode_sequence = probe
    try:
        start = process_time()
        _, profile = module._build_profile_worker(task)
        total = process_time() - start
    finally:
        module._decode_sequence = original
    return profile, decoded, dict(total=total, decode=elapsed)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("directory", "candidate", "output"):
        p.add_argument(name, type=Path)
    p.add_argument("--count", type=int, default=120)
    args = p.parse_args()
    cpus = pin_cores(1)
    spec = importlib.util.spec_from_file_location("orthohmm.search._trial", args.candidate)
    cand = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = cand
    spec.loader.exec_module(cand)
    # Only change worker code. The surrounding package and native kernels are fixed.
    matrix, bg = ref.get_matrix("BLOSUM62"), ref.get_background_freqs("BLOSUM62")
    tasks = []
    for i, file in enumerate(select(args.directory, args.count)):
        records = _read_fasta(file)
        if 3 <= len(records) <= 200:
            tasks.append((i, list(records), [encode_sequence(s) for s in records.values()], matrix, bg))
    if not tasks:
        raise ValueError("No eligible inputs")
    rows = []
    for rep in range(4):
        totals = [dict(total=0., decode=0.) for _ in range(2)]
        for index, task in enumerate(tasks):
            result = [None, None]
            for arm in (0, 1)[::(-1)**(index+rep)]:
                result[arm] = measure((ref, cand)[arm], task)
                for k, v in result[arm][2].items():
                    totals[arm][k] += v
            if result[0][1] != result[1][1]:
                raise ValueError("Decoded residues changed")
            compare(result[0][0], result[1][0])
        rows.append(totals)
        print(rep, totals, flush=True)
    with args.output.open("x") as out:
        json.dump(dict(cpus=cpus, paired=rows, ref=digest(Path(ref.__file__)),
                       cand=digest(args.candidate), tasks=len(tasks),
                       residues=sum(len(s) for t in tasks for s in t[2]),
                       peak_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss), out)


if __name__ == "__main__":
    main()
