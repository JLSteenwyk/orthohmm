"""S11. Earlier matched search comparison, separate from recovery and the validation simulations."""
import argparse
from pathlib import Path

from expansion import signed
from plates import (HMM, INK, NEUTRAL, SUB, dot, equal, index,
                    line, panel, plate, rect, rows, save, text)
from simulation_panel import NAMES


ORDER = [k for k in NAMES if k != "all"] + ["overall"]
METRICS = {"homology_recall": "Homology recall", "precision": "Ortholog precision",
           "recall": "Ortholog recall", "f1": "Ortholog F1"}
PATHS = {"same_edges": "Shared edges", "shared_hits": "Shared hits, different edges",
         "arm_hits": "Search-specific hit required", "other_edge": "Other edge required",
         "unconnected": "No path"}
NUMBERS = ("hmm_tp", "hmm_fp", "diamond_tp", "diamond_fp")


def population():
    effects = index(rows("R905_effects"), "condition", "metric")
    parts = index(rows("R905_contributions", axis="path", condition="overall"), "part")
    for c in ORDER:
        for m in METRICS:
            row = effects[c, m]
            equal(float(row["hmm"])-float(row["diamond"]), float(row["delta"]))
            if int(row["cases"]) != (35 if c == "overall" else 5):
                raise ValueError((c, m))
        r = effects[c, "f1"]
        if not -2 <= float(r["adjusted_low"])*100 <= float(r["delta"])*100 <= float(
                r["adjusted_high"])*100 <= 18:
            raise ValueError("F1 interval")
    for m in ("precision", "recall", "f1"):
        equal(sum(float(parts[k,][m+"_delta"]) for k in PATHS), float(effects["overall", m]["delta"]))
    return effects, parts


def number(fig, x, y, label, bold=False, header=False):
    text(fig, x, y, label, 8.8 if header else 9, bold or header, "right", SUB if header else INK)


def headers(fig, y, suffix=""):
    number(fig, 171, y, "HMM"+suffix, header=True)
    number(fig, 236, y, "DIAMOND"+suffix, header=True)
    number(fig, 493, y, "Change", header=True)


def pooled(fig, effects, layout):
    panel(fig, 4, 10, "A", "Mean scores across 35 simulated datasets")
    headers(fig, 29, " (%)")
    text(fig, 351, 29, "HMM minus DIAMOND (points)", 8.8, True, "center", SUB)
    line(fig, 6, 39, 494, 39, NEUTRAL)
    if layout == "band":
        rect(fig, 5, 91.5, 490, 17)
    X = lambda v: 305+33*v
    line(fig, X(0), 41, X(0), 110, NEUTRAL)
    for j, (m, label) in enumerate(METRICS.items()):
        r = effects["overall", m]
        y = 49+17*j
        text(fig, 8, y, label, 9, j == 3)
        for x, arm in zip((171, 236), ("hmm", "diamond")):
            number(fig, x, y, f"{100*float(r[arm]):.2f}", j == 3)
        d = 100*float(r["delta"])
        if not -1 < d < 4:
            raise ValueError("Outside scale")
        line(fig, X(0), y, X(d), y, HMM, 1.25)
        dot(fig, X(d), y, HMM, 5)
        number(fig, 493, y, signed(d, 2), j == 3)
        if not j:
            line(fig, 6, y+8.5, 240, y+8.5)
    for v in range(-1, 5):
        text(fig, X(v), 118, signed(v, 0), 8.5, v == 0, "center", SUB)


def conditions(fig, effects, layout):
    panel(fig, 4, 145, "B", "Ortholog F1 by simulation condition")
    headers(fig, 164, " (%)")
    text(fig, 351, 164, "Difference in F1 (points)", 8.8, True, "center", SUB)
    line(fig, 6, 174, 494, 174, NEUTRAL)
    X = lambda v: 276+9.25*v
    if layout == "band":
        rect(fig, 5, 295, 490, 17)
    line(fig, X(0), 176, X(0), 313, NEUTRAL)
    for j, c in enumerate(ORDER):
        y = 184+17*j
        r = effects[c, "f1"]
        text(fig, 8, y, NAMES.get(c, "Mean"), 9, j == 7)
        for x, arm in zip((171, 236), ("hmm", "diamond")):
            number(fig, x, y, f"{100*float(r[arm]):.2f}", j == 7)
        lo, d, hi = [100*float(r[k]) for k in ("adjusted_low", "delta", "adjusted_high")]
        line(fig, X(lo), y, X(hi), y, INK, .95)
        if layout == "caps":
            for x in (X(lo), X(hi)):
                line(fig, x, y-2.7, x, y+2.7, INK, .75)
        dot(fig, X(d), y, HMM, 5.5)
        number(fig, 493, y, signed(d, 2), j == 7)
    line(fig, 6, 294, 494, 294)
    for v in (-2, 0, 4, 8, 12, 16):
        text(fig, X(v), 321, signed(v, 0), 8.5, v == 0, "center", SUB)


def support(fig, parts, layout):
    panel(fig, 4, 348, "C", "Ortholog pairs predicted with only one search")
    text(fig, 209, 366, "HMM only", 9.3, True, "center")
    text(fig, 329, 366, "DIAMOND only", 9.3, True, "center")
    line(fig, 156, 374, 262, 374)
    line(fig, 276, 374, 382, 374)
    text(fig, 8, 383, "Path before refinement", 8.8, True, color=SUB)
    xs = (206, 259, 326, 379)
    for x, label in zip(xs, ("True", "False", "True", "False")):
        number(fig, x, 383, label, header=True)
    number(fig, 493, 383, "F1 change (points)", header=True)
    line(fig, 6, 393, 494, 393, NEUTRAL)
    if layout == "band":
        rect(fig, 5, 480, 490, 17)
    total = dict((k, sum(float(r[k]) for r in parts.values())) for k in (*NUMBERS, "f1_delta"))
    for j, (key, label) in enumerate([*PATHS.items(), ("all", "Total")]):
        y = 403+17*j
        r = total if j == 5 else parts[key,]
        text(fig, 8, y, label, 9, j == 5)
        for x, k in zip(xs, NUMBERS):
            number(fig, x, y, f"{int(r[k]):,}", j == 5)
        number(fig, 493, y, signed(100*float(r["f1_delta"]), 2), j == 5)
    line(fig, 6, 479, 494, 479)


def main(folder, proofs):
    effects, parts = population()
    for layout in (("plain", "caps", "band") if proofs else ("band",)):
        fig = plate(501)
        pooled(fig, effects, layout)
        conditions(fig, effects, layout)
        support(fig, parts, layout)
        draft = layout != "band"
        save(fig, folder, "Figure_S11"+("-"+layout if draft else ""), proof=draft)


if __name__ == "__main__":
    args = argparse.ArgumentParser()
    args.add_argument("folder", type=Path)
    args.add_argument("--proofs", action="store_true")
    opt = args.parse_args()
    main(opt.folder, opt.proofs)
