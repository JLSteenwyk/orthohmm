"""R965. Rerun only the new requests at the inclusive length boundary."""
import os
import shutil
import sys

import numpy as np

import median_requests as design
from check_rescue import find, unique_order
from common import REC, digest, task_cpus, timed, write
from report import table
from screen_bridge import get_hits


def verify(n, allowed, hits, primary, expected):
    q, t, score = hits
    if not np.all(allowed[q]):
        raise ValueError("Unexpected boundary query")
    keys, order = unique_order(q.astype(np.int64)*n+t)
    seen = np.zeros(len(q), bool)
    if len(keys):
        # Look up only the boundary queries from each block of primary hits.
        for i in range(0, len(primary[0]), 2_000_000):
            part = slice(i, i+2_000_000)
            use = allowed[primary[0][part]]
            a, b, w = (x[part][use] for x in primary)
            shared, locations = find(keys, order, a.astype(np.int64)*n+b)
            if not np.array_equal(score[locations], w[shared]):
                raise ValueError("Repeated directed hit disagrees")
            seen[locations] = True
    novel = order[~seen[order]]
    x, y, _ = expected
    _, wanted = unique_order(x.astype(np.int64)*n+y)
    for a, b in zip(hits, expected, strict=True):
        if not np.array_equal(a[novel], b[wanted]):
            raise ValueError("Different inclusive boundary scores")
    return dict(accepted=len(q), common=int(seen.sum()), novel=len(novel),
                confirmed=design.fingerprint(*(v[novel] for v in hits)))


def run(label):
    cpu = task_cpus()
    if not 1 <= cpu <= 4 or shutil.disk_usage(REC).free < 200*2**30:
        raise ValueError("Resources")
    design.validate()
    ds = label.split("-")[1]
    dest = REC/"results"/label
    dest.mkdir()
    clock = {}
    with timed(clock, "inputs"):
        d, groups, lengths = design.prepare(ds)
        selected, bits, material, work, searches = design.trial(d, groups, lengths)
        stamp = design.require(ds, work)
        allowed = selected["inclusive"] & ~selected["original"]
        queries = np.flatnonzero(allowed).astype(np.int32)
        asks = work[1]["requests"]-work[0]["requests"]
        if len(queries) != work[1]["added"] or asks < len(queries) or work[1]["dropped"]:
            raise ValueError("Not a nested representative set")
        store, _, _ = design.source.database(d, groups, lengths)
    with timed(clock, "extra"):
        hits, count = design.source.mt.search(store, d.ids, d.sp, queries, bits[groups[queries]],
                                               "BLOSUM62", 1e-4, cpu)
    with timed(clock, "comparison"):
        design.check_scores(*hits, allowed, groups, d.sp, bits)
        extra = allowed[material[0]]
        audit = verify(d.n, allowed, hits, get_hits(d), tuple(v[extra] for v in material))
        if (not audit["accepted"] <= count <= asks
                or audit["novel"] != work[1]["novel"]-work[0]["novel"]):
            raise ValueError("Boundary counts")
        table(dest/"evidence.tsv", [dict(queries=len(queries), requests=asks, tested=count, **audit,
               all_hits=design.fingerprint(*hits), seconds=clock["extra"]["wall_s"],
               cpu=clock["extra"]["cpu_s"])])
    design.validate()
    write(dest/"verified.json", dict(dataset=ds, job=os.environ["SLURM_JOB_ID"], script=digest(__file__),
          clock=clock, design=stamp, searches=searches, threads=cpu, check=digest(design.__file__),
          search=digest(design.source.mt.__file__), files={"evidence.tsv": digest(dest/"evidence.tsv")}))


if __name__ == "__main__":
    run(sys.argv[1])
