"""R901: paired stress effects with unchanged assignments as the reference."""
from itertools import product

from common import HERE
from endpoint_tables import keyed, reconcile, values
from report import table
from validation_register import records

POINTS = (-1, 0, 1)
METRICS = ("precision", "recall", "f1")
MOVES = ("members_added", "members_lost", "cross_added", "cross_lost")
CHANGES = (*MOVES, "added_tp", "added_fp", "lost_tp", "removed_fp")


def effect(y, gate, rank):
    value = y[gate, rank] - y[0, 0]
    cutoff = y[gate, 0] - y[0, 0]
    score = y[0, rank] - y[0, 0]
    return value, cutoff, score, value - cutoff - score


def population(ds, controls, blocks):
    rows = sorted(blocks, key=lambda r: int(r["block"]))
    if not rows or [int(r["block"]) for r in rows] != list(range(len(rows))):
        raise ValueError("Incomplete score population")
    if ds == "qfo" and rows != records("R838_margins", dataset="qfo"):
        raise ValueError("QfO gate changed")
    total = lambda k: sum(int(r[k]) for r in rows)
    base = total("passed")
    if base != int(controls["hits"]) or total("tested") != int(controls["tested"]):
        raise ValueError("Different calibrations")
    return {-1: base-total("pass_by_one"), 0: base, 1: base+total("miss_by_one")}


def checks(r, anchor, counts, controls):
    gate, rank = int(r["gate"]), int(r["shift"])
    first = gate == rank == 0
    if (int(r["passed"]) != counts[gate] or int(r["passed"]) != int(r["common"])+int(r["novel"])
            or (not gate and int(r["novel"]) != int(controls["novel"]))):
        raise ValueError("Not the registered gate")
    reconcile(dict(anchor, negatives="NA"), dict(r, negatives="NA"))
    if any(int(r[k]) < 0 or (first and int(r[k]) != 0) for k in CHANGES):
        raise ValueError("Changed sham")
    if int(r["cross"]) != int(anchor["native"])+int(r["cross_added"])-int(r["cross_lost"]):
        raise ValueError("Cross-species accounting")
    if first and (r["partition"] != anchor["groups_hash"] or r["native"] != anchor["pair_hash"]):
        raise ValueError("Different predictions")
    for metric, a, b in zip(METRICS, values(r), values(anchor), strict=True):
        if float(r["delta_"+metric]) != a-b or (first and a != b):
            raise ValueError("Different contrast")


def panels():
    anchors = records("R530_scores", mask="15")
    data = keyed(records("R900_scores"), "mode", "endpoint", "gate", "shift")
    signals, effects = [], []
    for ds in ("ob", "three", "qfo"):
        controls, = records("R832_design", dataset=ds)
        counts = population(ds, controls, records("R900_checks", dataset=ds))
        settings = {}
        for anchor in anchors:
            if anchor["dataset"] != ds:
                continue
            mode, endpoint = anchor["mode"], anchor["endpoint"]
            grid = {}
            for gate, rank in product(POINTS, repeat=2):
                r = data.pop((mode, endpoint, str(gate), str(rank)))
                if r["dataset"] != ds:
                    raise ValueError("Wrong study")
                checks(r, anchor, counts, controls)
                grid[gate, rank] = r
                summary = {k: r[k] for k in ("passed", "common", "novel", "groups", "singletons",
                           "cross", "partition", "native", *MOVES)}
                if settings.setdefault((mode, gate, rank), summary) != summary:
                    raise ValueError("Changed product across endpoints")
            for metric in METRICS:
                series = {k: float(r[metric]) for k, r in grid.items()}
                for gate, rank in product((-1, 1), repeat=2):
                    joint, admission, score, interaction = effect(series, gate, rank)
                    effects.append(dict(dataset=ds, mode=mode, endpoint=endpoint, metric=metric, gate=gate,
                        shift=rank, baseline=series[0, 0], joint=joint, gate_only=admission, rank_only=score,
                        interaction=interaction))
        for gate in POINTS:
            population_sizes = {(s["passed"], s["common"], s["novel"]) for (m, g, r), s in settings.items() if g == gate}
            if len(population_sizes) != 1:
                raise ValueError("Admission depends on rank or mode")
        for (mode, gate, rank), s in settings.items():
            signals.append(dict(dataset=ds, mode=mode, gate=gate, shift=rank, **s))
    if data or len(signals) != 54 or len(effects) != 120:
        raise ValueError("Incomplete stress grid")
    return signals, effects


def run():
    signals, effects = panels()
    table(HERE/"R901_counts.tsv", signals)
    table(HERE/"R901_effects.tsv", effects)
