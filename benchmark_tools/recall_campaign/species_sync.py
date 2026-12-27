"""R616. Synchronous consistency of partial 1:1 HMM matches across species."""
import os
import sys

from numba import njit
import numpy as np

from orthohmm.recovery_evidence import leaders
from common import REC, digest, timed, write
import prior_influence as prior
from report import table

FLOORS = {"unique": 0., "clear": .15}


@njit(cache=True)
def mutual(sp, directed):
    out = np.full_like(directed, -1)
    for x in range(len(sp)):
        for s in range(directed.shape[1]):
            y = directed[x, s]
            if y >= 0 and directed[y, sp[x]] == x:
                out[x, s] = y
    return out


@njit(cache=True)
def anchor(sp, hits, floor):
    slot = np.full((len(sp), int(sp.max()) + 1), -1, np.int32)
    for x in range(len(sp)):
        for i in range(hits.offsets[x], hits.offsets[x + 1]):
            y = hits.target[i]
            if (sp[x] != sp[y] and hits.runner_up[i] < hits.score[i] and
                    hits.runner_up[i] <= (1. - floor) * hits.score[i]):
                slot[x, sp[y]] = y
    return mutual(sp, slot)


@njit(cache=True)
def step(sp, start, paths):
    """Strict majority by source and target, against an immutable vote."""
    n, m = paths.shape
    out = np.full_like(paths, -1)
    # Count repeated nominations by target gene, but only clear touched entries.
    touch = np.empty(m*m, np.int32)
    votes = np.zeros(n, np.int32)
    cast = np.zeros(m, np.int32)
    for x in range(n):
        length = 0
        cast[:] = 0
        for s in range(m):
            y = start[x, s]
            if y >= 0:
                touch[length] = y
                length += 1
                votes[y] = 1
                cast[s] = 1
        for s in range(m):
            z = paths[x, s]
            if z < 0:
                continue
            for t in range(m):
                y = paths[z, t]
                if t == sp[x] or y < 0:
                    continue
                if votes[y] == 0:
                    touch[length] = y
                    length += 1
                votes[y] += 1
                cast[t] += 1
        for j in range(length):
            y = touch[j]
            t = sp[y]
            if 2*votes[y] > cast[t] and (votes[y] >= 2 or start[x, t] == y):
                out[x, t] = y
            votes[y] = 0
    return mutual(sp, out)


@njit(cache=True)
def evidence(sp, paths, keys):
    """Independently enumerate both directions. Do not count the anchor vote."""
    n, m = paths.shape
    agree = np.empty(len(keys), np.uint16)
    possible = np.empty(len(keys), np.uint16)
    for i in range(len(keys)):
        x, y = divmod(keys[i], n)
        a, b = sp[x], sp[y]
        shared = left = right = 0
        for s in range(m):
            if s == a or s == b:
                continue
            u, v = paths[x, s], paths[y, s]
            shared += u >= 0 and u == v
            left += u >= 0 and paths[u, b] >= 0
            right += v >= 0 and paths[v, a] >= 0
        agree[i], possible[i] = shared, max(left, right)
    return agree, possible


def encode(sp, anchor_map, paths, result, cycle):
    x, t = np.nonzero(result >= 0)
    y = result[x, t]
    if (not np.array_equal(result[y, sp[x]], x) or not np.array_equal(sp[y], t)
            or np.any(sp[x] == t)):
        raise ValueError("Not a partial bijection")
    keep = x < y
    present = anchor_map[x[keep], t[keep]] == y[keep]
    keys = x[keep].astype(np.int64)*len(sp) + y[keep]
    order = np.argsort(keys)
    keys, present = keys[order], present[order]
    found, total = evidence(sp, paths, keys)
    if np.any(found > total) or np.any(np.diff(keys) <= 0):
        raise ValueError("Inconsistent votes")
    if cycle:
        if np.any(2*found.astype(np.int32) + present <= total) or np.any(~present & (found < 2)):
            raise ValueError("Insufficient bidirectional support")
    elif not np.all(present):
        raise ValueError("Absent direct seed")
    direct, available = evidence(sp, anchor_map, keys) if cycle > 1 else (found, total)
    return dict(keys=keys, anchored=present, support=found, available=total,
                original=direct, original_available=available)


def synchronize(sp, h, floor):
    if (not 0 <= floor < 1 or sp.ndim != 1 or not len(sp) or sp.dtype.kind not in "iu"
            or np.min(sp) < 0 or np.max(sp) >= 512):
        raise ValueError("Unsupported roster")
    start = anchor(sp, h, floor)
    current = start
    for cycle in range(3):
        old = current
        if cycle:
            current = step(sp, start, old)
        yield cycle, encode(sp, start, old, current, cycle)


def run(ds, dest):
    prior.ti.validate()
    clock, census = {}, []
    dest.mkdir()
    with timed(clock, "read"):
        d = prior.Input(ds)
        _, _, initial, targeted = prior.source(d)
        inputs = dict(primary=digest(d.out/prior.WORKING/"high_sensitivity_checkpoint/manifest.json"),
                      secondary=digest(REC/f"results/R053-{ds}/verified.json"))
    with timed(clock, "leaders"):
        h = leaders(d.sp, initial, targeted)
    for name, cutoff in FLOORS.items():
        n0 = None
        with timed(clock, name):
            for cycle, row in synchronize(d.sp, h, cutoff):
                if cycle == 0:
                    n0 = len(row["keys"])
                retained = int(row["anchored"].sum())
                n = len(row["keys"])
                census.append(dict(layer=name, cycle=cycle, pairs=n, retained=retained,
                    gained=n-retained, lost=n0-retained, uncorroborated=int((row["original"]==0).sum()),
                    inferred_only=int((~row["anchored"] & (row["original"]==0)).sum())))
                print(census[-1], flush=True)
                np.savez(dest/f"{name}{cycle}.npz", **row)
    table(dest/"census.tsv", census)
    prior.ti.validate()
    write(dest/"verified.json", dict(dataset=ds, job=os.environ["SLURM_JOB_ID"], clock=clock,
          code=digest(__file__), source=digest(prior.__file__), inputs=inputs,
          files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1], REC/"results"/sys.argv[2])
