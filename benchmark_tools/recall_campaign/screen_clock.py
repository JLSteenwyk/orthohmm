"""R177: can divergence calibration make actual multi-copy family trees reliable?"""
import argparse
import os
import time
import numpy as np

import copy_clock as model
from common import REC, digest, timed, write
from reference import Dataset
from screen_combine import cache
from screen_islands import controls
from screen_outgroup import score


def estimate(d, original):
    data = cache(d, "R119", "evidence")
    events = cache(d, "R122", "events")
    if not np.array_equal(data["keys"], events["keys"]):
        raise ValueError("Alignment not bound to the chosen tree")
    use = (events["codes"] == 1) & (data["values"][:,0] > 0)
    return model.background(d.sp, original, data["keys"][use], data["values"][use,0])


def align(d, chosen, bg, support, mode):
    inputs, job = {"famsa": (("R010", "R036"), "R114b"),
                   "mafft": (("R027", "R047"), "R115b")}[mode]
    aligned = cache(d, job, "evidence")
    if not np.array_equal(aligned["keys"], support["keys"]):
        raise ValueError("Unbound quartet table")
    shadow = np.full(d.n, -1, np.int64)
    keys = []
    for label in inputs:
        data = cache(d, label, "calls")
        used = data["family"] >= 0
        if np.any(shadow[used] >= 0):
            raise ValueError("Overlapping candidate families")
        shadow[used] = data["roots"][used]
        keys.append(data["pairs"])
    if not np.array_equal(np.sort(np.concatenate(keys)), support["keys"][support[mode]]):
        raise ValueError("Tree call disagrees with proposal")
    return model.describe(d.sp, chosen, bg, support, aligned["values"], shadow, mode, aligned["complete"])


def variants(g, support, f, m):
    for name, mask in model.rules(f, m, support):
        t, c = time.monotonic(), time.process_time()
        extra = support["keys"][mask]
        new, joins = model.project(g, extra)
        yield name, new, extra, joins, dict(wall_s=time.monotonic()-t,cpu_s=time.process_time()-c)


def run(d, dest, clock):
    with timed(clock, "prepare"):
        selected = cache(d, "R135", "phy")
        _, _, _, original, before = controls(d)
        support = cache(d, "R051", "support")
    with timed(clock, "estimate"):
        bg = estimate(d, original)
    with timed(clock, "copy_rate"):
        f, m = [align(d, selected["groups"], bg, support, mode) for mode in ("famsa","mafft")]
        print("eligible", f["eligible"].sum(), m["eligible"].sum(), flush=True)
    with timed(clock, "score"):
        score(d, dest, selected, before["phy"], variants(selected["groups"], support, f, m))
    write(dest / "verified.json", dict(dataset=d.name, clock=clock, job=os.environ["SLURM_JOB_ID"],
          code=digest(__file__), method=digest(model.__file__), files={"scores.tsv":digest(dest / "scores.tsv")}))


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("dataset", choices=("qfo",))
    p.add_argument("run")
    args = p.parse_args()
    dest = REC / "results" / args.run
    dest.mkdir()
    clock = {}
    with timed(clock, "load"):
        d = Dataset(args.dataset)
    run(d, dest, clock)
