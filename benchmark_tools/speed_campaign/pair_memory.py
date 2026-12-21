"""Measure the cluster aggregation step in fresh Linux child processes."""
import argparse
import hashlib
import json
import multiprocessing as mp
from pathlib import Path
import resource
import runpy
import time

import numpy as np

from orthohmm.accuracy import read_index_clusters
from profile_cli import pin_cores


def measure(source, groups, hits, n, conn):
    aggregate = runpy.run_path(str(source))["_cluster_pair_arrays"]
    start = time.monotonic()
    cpu = time.process_time()
    arrays = aggregate(groups, *hits, n)
    cpu = time.process_time() - cpu
    elapsed = time.monotonic() - start
    peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    conn.send(dict(cpu=cpu, elapsed=elapsed, peak_kib=peak, pairs=len(arrays[0]),
                   arrays=[(a.dtype.str, a.shape, hashlib.sha256(a).hexdigest())
                           for a in arrays]))
    conn.close()


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("checkpoint", type=Path)
    ap.add_argument("clusters", type=Path)
    ap.add_argument("sources", nargs="+", type=Path)
    ap.add_argument("--repeat", type=int, default=4)
    args = ap.parse_args()
    pin_cores(1)
    names = (args.checkpoint/"gene_names.txt").read_text().splitlines()
    groups = read_index_clusters(str(args.clusters), names)
    if sorted(g for group in groups for g in group) != list(range(len(names))):
        raise ValueError("Expected a complete partition")
    hits = [np.load(args.checkpoint/f"hit_{name}.npy", allow_pickle=False)
            for name in ("queries", "targets", "scores")]
    context = mp.get_context("fork")
    expected = None
    for rep in range(args.repeat):
        for source in args.sources[::-1 if rep % 2 else 1]:
            read, write = context.Pipe(duplex=False)
            proc = context.Process(target=measure, args=(source, groups, hits, len(names), write))
            proc.start()
            write.close()
            with read:
                observed = read.recv()
            proc.join()
            if proc.exitcode:
                raise RuntimeError(f"Measurement failed: {source}, {proc.exitcode}")
            if expected is None:
                expected = observed["arrays"]
            if expected != observed["arrays"]:
                raise ValueError(f"Aggregate mismatch for {source}")
            print(json.dumps(dict(rep=rep, source=str(source), hits=len(hits[0]),
                                  **observed)), flush=True)


if __name__ == "__main__":
    main()
