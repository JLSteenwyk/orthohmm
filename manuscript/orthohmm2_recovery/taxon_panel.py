"""S10. Same 48 scored species in all comparisons; nested samples are not replicates."""
import argparse
from pathlib import Path
from statistics import mean

from expansion import signed
from plates import (COLORS, INK, NEUTRAL, OFP, OFS, PAPER, PHY, RULE, SEQ, SUB,
                    dot, equal, index, line, panel, plate, rect, rows, save, text)


MODES = ("phy", "seq")
SIZES = ("48", "49", "50", "51")
NAMES = ((PHY, OFP), (SEQ, OFS))
COLS = (("precision", -10, 5, (-10, -5, 0, 5)),
        ("recall", 0, 16, (0, 4, 8, 12, 16)), ("f1", -3, 12, (-3, 0, 4, 8, 12)))
ORDERS = ("control", "recovery", "of")


def data():
    scores = rows("R707_effects", scope="shared48")
    levels = index([s for s in scores if s["contrast"] == "level" and s["measure"] == "f1"],
                   "mode", "taxa", "arm")
    changes = index([s for s in scores if s["contrast"] == "vs_control"], "mode", "taxa", "measure")
    ablation = index(rows("R794_effects", scope="shared48", arm="recovery",
                          contrast="no_large_minus_observed"), "mode", "taxa", "measure")
    for r in (*levels.values(), *changes.values(), *ablation.values()):
        if r["n"] != "8" or r["valid_draws"] != "20000":
            raise ValueError("Incomplete panel")
    matched = rows("R753_verified")
    if len(matched) != 32 or sum(int(r["matched_scores"]) for r in matched) != 384:
        raise ValueError("Unverified counts")
    for key, r in levels.items():
        mode, n, arm = key
        part = rows("R706_scores", scope="shared48", mode=mode, taxa=n, arm=arm)
        if len(index(part, "seed")) != 8:
            raise ValueError("Missing history")
        equal(mean(float(v["f1"]) for v in part), float(r["mean"]))
    return levels, changes, ablation


def trajectories(fig, levels, layout):
    panel(fig, 4, 10, "A", "Mean pair F1 (%) for the 48 species present in every input")
    for j, mode in enumerate(MODES):
        method, peer = NAMES[j]
        first = 26 + j*249
        hi = 98 - j*20
        Y = lambda v: 25 + 6.8*(hi-v)
        X = lambda i: first+39*i
        if layout == "band":
            rect(fig, X(1)+19.5, 25, 66.5, 108.8)
        for tick in range(hi-16, hi+1, 4):
            line(fig, first-5, Y(tick), X(3)+8, Y(tick))
            text(fig, first-9, Y(tick), str(tick), 8.4, False, "right", SUB)
        if layout == "rule":
            line(fig, X(1)+19.5, 25, X(1)+19.5, Y(hi-16), NEUTRAL, .65, ls=(0, (3, 3)))
        for i, n in enumerate(SIZES):
            text(fig, X(i), 145, n, 8.7, i == 2, "center")
        text(fig, first+56, 159, "Input species", 8.8, True, "center")
        for name, label in zip(ORDERS, (method, method, peer)):
            base = name == "control"
            color = COLORS[label]
            points = [Y(100*float(levels[mode, n, name]["mean"])) for n in SIZES]
            for i, y in enumerate(points):
                if i:
                    line(fig, X(i-1), points[i-1], X(i), y, color, 1.45,
                         ls=(0, (3, 2)) if base else "-")
                dot(fig, X(i), y, "white" if base else color, 5.6, color if base else INK, 1.2 if base else .48)
            x = X(3)+12
            y = points[-1]
            text(fig, x, y-5 if name != "of" else y, label, 9, True)
            if name != "of":
                text(fig, x, y+6, "Control" if base else "Recovery", 8.6, False, color=SUB)


def differences(fig, top, letter, title, entries, sizes, layout):
    panel(fig, 4, top, letter, title)
    y0 = top+45
    bottom = y0+(2*len(sizes)-1)*17+14
    text(fig, 4, top+28, "Method", 8.5, True)
    text(fig, 94, top+28, "Species", 8.5, True, "right")
    line(fig, 4, top+36, 496, top+36, NEUTRAL)
    line(fig, 4, bottom, 496, bottom, NEUTRAL)
    for c, (key, a, b, ticks) in enumerate(COLS):
        left = 108+c*131
        def X(v):
            if not a <= v <= b:
                raise ValueError((key, v))
            return left+81*(v-a)/(b-a)
        text(fig, left+40.5, top+15, "F1" if key=="f1" else key.title(), 9.1, True, "center")
        for tick in ticks:
            text(fig, X(tick), top+28, str(tick).replace("-","\N{MINUS SIGN}"), 8.2, False, "center", SUB)
            line(fig, X(tick), top+36, X(tick), bottom, NEUTRAL if tick==0 else RULE, .75 if tick==0 else .45)
        for j, mode in enumerate(MODES):
            method = NAMES[j][0]
            for i, n in enumerate(sizes):
                y = y0+17*(i+j*len(sizes))+4*j
                if c == 0:
                    if not i:
                        text(fig, 4, y, method, 8.6, True)
                        if j:
                            line(fig, 4, y-10, 496, y-10)
                    text(fig, 88, y, n, 8.8, n == "50", "right")
                    if layout == "band" and n == "50" and letter == "B":
                        rect(fig, 2, y-8, 495, 33, PAPER)
                part = entries[mode, n, key]
                avg, lo, hi = (100*float(part[k]) for k in ("mean", "low", "high"))
                line(fig, X(lo), y, X(hi), y, INK, .92)
                dot(fig, X(avg), y, COLORS[method], 5.4)
                text(fig, left+123, y, signed(avg, 2), 8.65, False, "right")


def main(folder, proofs):
    values, changes, ablated = data()
    for layout in (("plain", "rule", "band") if proofs else ("band",)):
        fig = plate(505)
        trajectories(fig, values, layout)
        differences(fig, 184, "B", "Adding family recovery (percentage points)", changes, SIZES, layout)
        differences(fig, 383, "C", "Omitting the large-copy split with recovery on (percentage points)",
                    ablated, SIZES[2:], layout)
        draft = layout != "band"
        save(fig, folder, "Figure_S10"+("-"+layout if draft else ""), proof=draft)


if __name__ == "__main__":
    args = argparse.ArgumentParser()
    args.add_argument("folder", type=Path)
    args.add_argument("--proofs", action="store_true")
    p = args.parse_args()
    main(p.folder, p.proofs)
