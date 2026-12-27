"""R807. Do distinct full profiles tied on retained endpoints pass together?

Independent standard-library reader for R806. Run inside a clone of the
research branch; needs compact screen summaries, not the working archive.
"""
import csv
from collections import defaultdict
from hashlib import sha256
from pathlib import Path

ROOT = Path(__file__).resolve().parent
ALL = ("OrthoBench", "VGNC", "SwissTrees", "TreeFam-A", "Three Kingdoms")
METRICS = ("precision", "recall", "f1")


def read(name, expected=None):
    raw = (ROOT / (name + ".tsv")).read_bytes()
    if expected and sha256(raw).hexdigest() != expected:
        raise ValueError("Different source: " + name)
    return csv.DictReader(raw.decode().splitlines(), delimiter="\t")


def collapse(pairs):
    blocks = defaultdict(lambda: [0, 0])
    for outcome, ok in pairs:
        blocks[outcome][int(ok)] += 1
    mixed = [(n, p) for n, p in blocks.values() if n and p]
    return dict(visible_vectors=len(blocks),
                always_fail=sum(p == 0 for n, p in blocks.values()),
                always_pass=sum(n == 0 for n, p in blocks.values()),
                mixed=len(mixed),
                mixed_failing_profiles=sum(n for n, _ in mixed),
                mixed_passing_profiles=sum(p for _, p in mixed),
                full_vectors=sum(n + p for n, p in blocks.values()),
                fail=sum(n for n, p in blocks.values()),
                pass_all=sum(p for n, p in blocks.values()))


def outcomes():
    panels = defaultdict(set)
    for meta in read("R645_sources"):
        if meta["scope"] not in ("pre", "full"):
            continue
        by = defaultdict(dict)
        for z in read(meta["screen"] + "_scores", meta["scores_sha"]):
            key = z["mode"], z["experiment"]
            ep = z["endpoint"]
            if ep in by[key]:
                raise ValueError("Duplicate score")
            by[key][ep] = tuple(float(z[k]) for k in METRICS)
        if len(by) != int(meta["arms"]):
            raise ValueError("Incomplete arms")
        for (mode, _), scores in by.items():
            panels[mode].add(tuple(scores[k] for k in ALL))
    return panels


def report():
    controls = {(r["experiment"], r["mode"], r["benchmark"]):
                (float(r["precision"]), float(r["f1"])) for r in read("BENCHMARK_SUMMARY")}
    data = outcomes()
    checked = set()
    for r in read("R806_omissions"):
        if r["subset"] != "pass":
            continue
        mode, gate, mask = (r[k] for k in ("mode", "gate", "omitted"))
        key = mode, gate, mask
        if key in checked:
            raise ValueError("Duplicate input")
        checked.add(key)
        panels = ["historical", "R002"]
        if gate == "all_point":
            panels.append("R134-supported")
        elif gate != "initial_point":
            raise ValueError("Unrecognized guard")
        skip = {"QfO": ALL[1:4], "supporting": ALL[-2:]}.get(mask, (mask,))
        mins = [[controls[p, "OrthoHMM2-"+mode.title(), ep] for p in panels] for ep in ALL]
        result = []
        for scores in data[mode]:
            rejected = {ep for ep, (p, _, f), bounds in zip(ALL, scores, mins, strict=True)
                        if any(p < lp or f < lf for lp, lf in bounds)}
            if rejected.issubset(skip):
                result.append((tuple(a[:2] for e, a in zip(ALL, scores) if e not in skip),
                               not rejected))
        block = collapse(result)
        if any(block[k] != int(r[k]) for k in ("visible_vectors", "full_vectors", "fail", "pass_all")):
            raise ValueError("Point guard mismatch: " + str(key))
        yield dict(mode=mode, gate=gate, omitted=mask, **block)
    if len(checked) != 28:
        raise ValueError("Incomplete guard readback")


def run():
    result = list(report())
    with (ROOT / "R807_collisions.tsv").open("w") as out:
        writer = csv.DictWriter(out, fieldnames=list(result[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(result)


if __name__ == "__main__":
    run()
