"""Draw S2-S6 at the same 500 pt print width as the main Iris proof."""

import argparse
import csv
from hashlib import sha256
from importlib.metadata import version
from pathlib import Path
from statistics import median

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import FuncFormatter
import numpy as np

from build_iris_figures import ROOT, WIDTH, axes, heading, text, write_json
from figure_style import (
    BLUE_LIGHT,
    GRID,
    HMM,
    INK,
    LIGHT,
    NEUTRAL,
    ORANGE_DARK,
    ORANGE_LIGHT,
    TEAL,
    configure,
)
import illustrated_workflow as workflow
import supplement_data as source


SIZES = {
    "figS2_runtime": 373,
    "figS3_robustness": 538,
    "figS4_modes": 500,
    "figS5_components": 527,
    "figS6_coverage": 540,
}
COLORS = {
    "OrthoHMM1": NEUTRAL,
    "OrthoHMM2-Seq": BLUE_LIGHT,
    "OrthoHMM2-Phy": HMM,
    "OrthoFinder-Seq": ORANGE_LIGHT,
    "OrthoFinder-Phy": ORANGE_DARK,
}
SIGNED = FuncFormatter(lambda n, _: f"{n:+g}" if n else "0")


def page(n):
    return plt.figure(figsize=(WIDTH / 72, list(SIZES.values())[n - 2] / 72))


def rule(fig, y, x1=4, x2=496):
    h = fig.get_figheight() * 72
    fig.add_artist(
        Line2D(
            [x1 / WIDTH, x2 / WIDTH], [1 - y / h] * 2, color=LIGHT, lw=0.55, transform=fig.transFigure
        )
    )


def centered(fig, x, y, label, sz=8.5, **kwargs):
    return text(fig, x, y, label, sz, ha="center", **kwargs)


def point(ax, x, y, color, diameter=5):
    ax.scatter(x, y, s=diameter**2, fc=color, ec=INK, lw=0.5, zorder=4)


def facet(ax):
    ax.spines[["top", "right", "left"]].set_visible(False)
    ax.tick_params(axis="y", length=0)
    ax.grid(axis="x", lw=0.6, color=GRID)


def runtime(data):
    fig = page(2)
    times = data["repeats"]
    for idx, (key, title) in enumerate(
        [
            ("elapsed", "Elapsed time through orthogroup inference"),
            ("search", "Initial homology search"),
        ]
    ):
        top = idx * 192
        heading(fig, 4, top + 10, "AB"[idx], title)
        ax = axes(fig, 99, top + 50, 179, 96)
        ax.set(xlim=(0, 300), ylim=(2.5, -0.5), xticks=range(0, 301, 60), yticks=[])
        facet(ax)
        ax.set_xlabel("Median time (s)", fontsize=9)
        centered(fig, 346, top + 32, "Repeat times (s)", 9, weight="bold")
        centered(fig, 437, top + 32, "Median (s)", 8.5, weight="bold")
        centered(fig, 479, top + 32, "Ratio", 8.5, weight="bold")
        for j in range(3):
            centered(fig, 306 + j * 40, top + 45, str(j + 1), 8, color=NEUTRAL)
        med = median(r[key] for r in times if r["method"] == "OrthoHMM1")
        for i, label in enumerate(source.TIMING.values()):
            vals = sorted((r["repeat"], r[key]) for r in times if r["method"] == label)
            typical = median(t for _, t in vals)
            ax.barh(i, typical, height=0.46, color=COLORS[label])
            y = top + 66 + 32 * i
            text(fig, 4, y, label, 9.3)
            for j, t in vals:
                centered(fig, 306 + 40 * (j - 1), y, f"{t:.2f}", 8.5)
            centered(fig, 437, y, f"{typical:.2f}", 8.8, weight="bold")
            centered(fig, 479, y, f"{med / typical:.2f}x", 8.5)
    rule(fig, 185)
    return fig


def intervals(ax, y, lo, value, hi, color):
    ax.plot([lo, hi], [y, y], lw=1.25, color=INK, zorder=2)
    ax.vlines([lo, hi], y - 0.105, y + 0.105, lw=0.75, color=INK)
    point(ax, value, y, color, 5.8)


def robustness(data):
    fig = page(3)
    heading(fig, 4, 10, "A", "Weighted OrthoBench scores: OrthoHMM2-Phy minus OrthoFinder-Phy")
    ax = axes(fig, 83, 40, 240, 75)
    ax.set(xlim=(-30, 30), ylim=(2.5, -0.5), xticks=range(-30, 31, 10), yticks=[])
    facet(ax)
    ax.axvline(0, lw=0.9, color=NEUTRAL)
    ax.xaxis.set_major_formatter(SIGNED)
    ax.set_xlabel("Difference (percentage points)", fontsize=9)
    centered(fig, 362, 29, "Difference", weight="bold")
    centered(fig, 450, 29, "95% interval", weight="bold")
    for i, row in enumerate(data["intervals"]):
        y = 52.5 + 25 * i
        value = row["delta"]
        text(fig, 5, y, row["metric"], 9)
        intervals(ax, i, row["lower"], value, row["upper"], HMM if value > 0 else ORANGE_DARK)
        centered(fig, 362, y, f"{value:+.2f}", 9, weight="bold")
        centered(fig, 450, y, f"[{row['lower']:+.2f}, {row['upper']:+.2f}]", 9)
    rows = sorted(data["families"], key=lambda r: r["delta"])
    heading(fig, 4, 169, "B", "Family F1 differences across the 70 reference groups")
    ax = axes(fig, 49, 207, 435, 102)
    ax.set(xlim=(0.1, 70.9), ylim=(-56, 95), xticks=[], yticks=[-50, -25, 0, 25, 50, 75])
    ax.yaxis.set_major_formatter(SIGNED)
    ax.set_ylabel("Difference (points)", fontsize=8.6)
    ax.spines["bottom"].set_visible(False)
    ax.axhline(0, color=NEUTRAL, lw=0.75)
    ax.grid(axis="y", lw=0.55, color=GRID)
    counts = [
        sum(r["delta"] < 0 for r in rows),
        sum(r["delta"] == 0 for r in rows),
        sum(r["delta"] > 0 for r in rows),
    ]
    for x, label, n, col in zip(
        (50, 244, 307),
        ("OrthoFinder-Phy higher", "Tied", "OrthoHMM2-Phy higher"),
        counts,
        (ORANGE_DARK, NEUTRAL, HMM),
    ):
        text(fig, x, 191, f"{label}: {n}", 8.8, weight="bold", color=col)
    for i, row in enumerate(rows, 1):
        value = row["delta"]
        col = HMM if value > 0 else ORANGE_DARK if value < 0 else NEUTRAL
        ax.plot([i, i], [0, value], color=col, lw=1)
        point(ax, i, value, col, 4)
        if row["family"] == "RefOG025":
            ax.annotate(
                row["family"],
                (i, value),
                xytext=(-10, 0),
                textcoords="offset points",
                va="center",
                ha="right",
                fontsize=8.5,
                arrowprops=dict(arrowstyle="-", lw=0.6, shrinkB=3, color=NEUTRAL),
            )
    centered(fig, 265, 319, "Reference groups ordered by family F1 difference", 8.6)
    heading(fig, 4, 346, "C", "Weighted F1 after leaving out one reference group at a time")
    ax = axes(fig, 49, 372, 435, 91)
    ax.set(
        xlim=(0.1, 70.9),
        ylim=(-0.95, 2.62),
        xticks=[1, 10, 20, 30, 40, 50, 60, 70],
        yticks=[-0.5, 0, 1, 2],
    )
    ax.yaxis.set_major_formatter(SIGNED)
    ax.set_ylabel("Difference (points)", fontsize=8.6)
    ax.set_xlabel("Omitted reference group number", fontsize=8.6)
    ax.axhline(0, color=NEUTRAL, lw=0.8)
    full = data["intervals"][0]["delta"]
    ax.axhline(full, color=INK, ls=(0, (3, 3)), lw=0.8)
    for r in rows:
        x = int(r["family"][-3:])
        value = r["without"]
        point(ax, x, value, HMM if value > 0 else ORANGE_DARK, 4.3)
        if r["family"] == "RefOG025":
            ax.annotate(
                f"Without RefOG025: {value:+.2f}",
                (x, value),
                xytext=(17, -1),
                textcoords="offset points",
                va="center",
                fontsize=8.5,
                arrowprops=dict(arrowstyle="-", color=INK, lw=0.6, shrinkB=4),
            )
    centered(fig, 265, 518, f"Dashed line: all 70 groups ({full:+.2f} points)", 8.8)
    return fig


def modes(data):
    fig = page(4)
    heading(fig, 4, 10, "A", "Sequence groups and phylogenetic pairs in Family0022538")
    # A four-protein group implies all four cross-species links; the tree supports two.
    _, tips = workflow.family()
    labels = [t["label"] for t in tips]
    for i, (label, color) in enumerate([("OrthoHMM2-Seq", BLUE_LIGHT), ("OrthoHMM2-Phy", HMM)]):
        x = 26 + i * 244
        centered(fig, x + 100, 34, label, 9.5, weight="bold")
        ax = axes(fig, x, 45, 200, 56)
        ax.set(xlim=(0, 200), ylim=(56, 0))
        ax.set_axis_off()
        edges = [(10, 10), (46, 46)] if i else [(10, 10), (10, 46), (46, 10), (46, 46)]
        for start, end in edges:
            ax.plot([46, 154], [start, end], color=color, lw=1.6)
        for j, y in enumerate((10, 46), 1):
            for x0, code, dx in [(46, labels[2 * j - 2], -19), (154, labels[2 * j - 1], 19)]:
                point(ax, x0, y, color, 10)
                ax.text(x0 + dx, y, code, fontsize=9, ha="center", va="center")
        centered(fig, x + 100, 118, ["Four group-derived pairs", "Two inferred ortholog pairs"][i], 9)
    rule(fig, 134)
    heading(fig, 4, 154, "B", "F1 by inference mode")
    for i, name in enumerate(source.COMPARISONS):
        x = 103 + i * 79
        centered(fig, x + 36, 178, name, 8.5, weight="bold")
        for j, tool in enumerate(("OrthoHMM2", "OrthoFinder")):
            (row,) = [r for r in data["modes"] if r["tool"] == tool and r["benchmark"] == name]
            a, b = row["sequence"], row["phylogeny"]
            ax = axes(fig, x, 191 + 99 * j, 72, 78)
            ax.set(
                xlim=(-0.25, 1.25),
                ylim=(-0.05, 1.06),
                xticks=[0, 1],
                xticklabels=["Seq", "Phy"],
                yticks=[0, 0.5, 1],
            )
            ax.grid(axis="y", lw=0.7, color=GRID)
            ax.spines[["left", "bottom"]].set_visible(False)
            ax.tick_params(length=0)
            col = COLORS[tool + "-Phy"]
            ax.plot([0, 1], [a, b], lw=1.45, color=col)
            point(ax, 0, a, COLORS[tool + "-Seq"], 6)
            point(ax, 1, b, col, 6)
            if i:
                ax.set_yticklabels([])
            else:
                text(fig, 5, 230 + j * 99, tool, 9, weight="bold", color=col)
            if not j:
                centered(fig, x + 36, 438, name, 8.5, weight="bold")
            y = 458 + 22 * j
            if not i:
                text(fig, 5, y, tool, 9, weight="bold", color=col)
            centered(fig, x + 36, y, f"{row['delta']:+.2f}", 9.5)
    heading(fig, 4, 412, "C", "F1 change from Seq to Phy (percentage points)")
    return fig


def components(data):
    fig = page(5)
    heading(fig, 4, 10, "A", "Eight matched configurations with initial HMM search retained")
    for x, label in [
        (55, "Profile refinement"),
        (161, "Candidate expansion"),
        (270, "Reconciliation"),
        (366, "OrthoBench F1"),
        (451, "SwissTrees F1"),
    ]:
        centered(fig, x, 33, label, 8.5, weight="bold")
    rule(fig, 44)
    for i, r in enumerate(data["cells"]):
        y = 56 + i * 17
        for x, k in [(55, "profile"), (161, "expansion"), (270, "reconciliation")]:
            centered(
                fig,
                x,
                y,
                "On" if r[k] else "Off",
                8.6,
                color=HMM if r[k] else NEUTRAL,
                weight="bold" if r[k] else "normal",
            )
        for x, k in [(366, "OB"), (451, "SwissTrees")]:
            centered(fig, x, y, f"{r[k]:.4f}", 8.8)
        if i == 3:
            rule(fig, y + 8.5)
    rule(fig, 188)
    heading(fig, 4, 207, "B", "Change in F1 when one component is switched on")
    for x, title in [(73, "Other components"), (225, "OrthoBench"), (405, "SwissTrees")]:
        centered(fig, x, 232, title, 9.4, weight="bold")
    for i, component in enumerate(source.FACTORS):
        y = 251 + i * 76
        text(fig, 5, y, component, 9.2, weight="bold")
        for j, r in enumerate(data["effects"][i * 4 : i * 4 + 4]):
            bits = [int(v[-1]) for v in r["off"].split("_")]
            labels = [
                f"{name} {'on' if flag else 'off'}"
                for k, (name, flag) in enumerate(zip(("Profile", "Expansion", "Reconciliation"), bits))
                if k != i
            ]
            text(fig, 12, y + 14 + j * 14, ", ".join(labels), 8.25)
    for i, k in enumerate(("OB", "SwissTrees")):
        x = 144 + i * 179
        ax = axes(fig, x, 244, 84, 228)
        ax.set(xlim=(-13, 32), ylim=(228, 0), yticks=[], xticks=[-10, 0, 10, 20, 30])
        facet(ax)
        ax.xaxis.set_major_formatter(SIGNED)
        ax.axvline(0, color=INK, lw=0.85)
        for j, r in enumerate(data["effects"]):
            y = 21 + (j // 4) * 76 + (j % 4) * 14
            delta = r[k + "_delta"]
            lo, hi = r[k + "_lower"], r[k + "_upper"]
            ax.plot([lo, hi], [y, y], color=INK, lw=1.15)
            ax.vlines([lo, hi], y - 2.1, y + 2.1, lw=0.65, color=INK)
            point(ax, delta, y, HMM if i == 0 else TEAL, 5.3)
            label = f"{delta:+.2f}  [{lo:+.2f}, {hi:+.2f}]".replace("+0.00", "0.00")
            text(fig, x + 174, 244 + y, label, 8, ha="right")
    centered(fig, 315, 504, "F1 change and adjusted interval (percentage points)", 9)
    return fig


# Fixed locations apply to labels only. The vertical values are conditional means,
# not scores recomputed from pooled protein coverage.
SCALES = {
    "EC": (
        (0.73, 0.995),
        [0.75, 0.80, 0.85, 0.90, 0.95],
        [(-7, -5), (8, 3), (8, 4), (-8, 1), (-8, -14), (-7, 7), (0, -18), (-12, -4), (0, -20), (8, 9)],
    ),
    "GO": (
        (0.392, 0.508),
        [0.40, 0.42, 0.44, 0.46, 0.48, 0.50],
        [(-7, -6), (8, 4), (8, 2), (-8, 2), (-7, -16), (-7, 6), (-7, -3), (-10, 3), (0, 17), (0, 16)],
    ),
    "FAS": (
        (0.53, 0.855),
        [0.55, 0.60, 0.65, 0.70, 0.75, 0.80, 0.85],
        [(-7, -7), (9, 8), (8, 4), (8, 0), (-7, -17), (-7, 6), (-7, -3), (-10, 0), (8, -16), (0, 17)],
    ),
}


def coverage(data, methods):
    fig = page(6)
    heading(fig, 4, 10, "A", "QfO proteins with at least one predicted cross-species partner")
    for x, label in [
        (44, "Configuration"),
        (187, "Coverage by proteome (%)"),
        (323, "Proteins"),
        (392, "Overall (%)"),
        (463, "Pairs"),
    ]:
        centered(fig, x, 32, label, 8.5, weight="bold")
    ax = axes(fig, 91, 43, 190, 135)
    ax.set(xlim=(-2, 102), xticks=[0, 25, 50, 75, 100], ylim=(9.5, -0.5), yticks=[])
    facet(ax)
    rows = data["coverage"]
    for i, row in enumerate(rows):
        label = row["method"]
        y = 43 + 13.5 * (i + 0.5)
        text(fig, 5, y, label, 8.4)
        dist = [d["coverage"] for d in data["proteomes"] if d["method"] == label]
        lo, q1, q3, hi = np.percentile(dist, [0, 25, 75, 100])
        ax.plot([lo, hi], [i, i], lw=0.85, color=NEUTRAL)
        ax.plot([q1, q3], [i, i], lw=3.5, color=LIGHT, solid_capstyle="butt")
        point(ax, row["coverage"], i, methods[label]["color"], 5.6)
        for x, fmt in [
            (344, f"{row['proteins']:,}"),
            (406, f"{row['coverage']:.2f}"),
            (493, f"{row['pairs']:,}"),
        ]:
            text(fig, x, y, fmt, 8.3, ha="right")
    order = ("OH-S", "OH-P", "OF-F", "OF-S", "SP", "PO", "FA", "OM", "BR", "HI")
    for i, (k, (limits, ticks, offsets)) in enumerate(SCALES.items()):
        top = 207 + i * 106
        heading(fig, 4, top, "BCD"[i], "Mean " + k + " similarity")
        ax = axes(fig, 44, top + 12, 420, 70)
        ax.set(xlim=(49, 81), xticks=[50, 55, 60, 65, 70, 75, 80], ylim=limits, yticks=ticks)
        ax.grid(axis="y", color=GRID, lw=0.6)
        if i == 2:
            ax.set_xlabel("Proteins with a cross-species partner (% of all 984,137 inputs)", fontsize=9)
        xy = {methods[r["method"]]["short"]: (r["coverage"], r[k]) for r in rows}
        for tag, (dx, dy) in zip(order, offsets, strict=True):
            (m,) = [m for m in methods.values() if m["short"] == tag]
            x, y = xy[tag]
            point(ax, x, y, m["color"], 5.7)
            arrow = None
            if abs(dx) >= 10 or abs(dy) >= 8:
                arrow = dict(arrowstyle="-", color=NEUTRAL, lw=0.6, shrinkA=1, shrinkB=4)
            ax.annotate(
                m["label"],
                (x, y),
                xytext=(dx, dy),
                textcoords="offset points",
                fontsize=8.2,
                ha="center" if dx == 0 else "left" if dx > 0 else "right",
                va="center",
                arrowprops=arrow,
            )
    return fig


# Captions and descriptions refer only to the checksummed, fixed comparison.
NOTES = {
    "figS2_runtime": (
        "Runtime on three bacterial proteomes",
        "A, Elapsed time through orthogroup inference, including startup but excluding optional sequence exports. "
        "B, Initial search time. Bars show medians. The ratio divides the OrthoHMM1 median by each row's median. "
        "Three sequential repeats used the same three bacterial proteomes (6,432 proteins) and a 16-core limit. "
        "OrthoHMM1 v0.1.0 used four phmmer workers with four threads each and four workers for later stages. "
        "OrthoHMM2 used 16 CPUs with four threads per search worker. The failed pilot was excluded. "
        "These shared-host times do not establish equal accuracy or scaling to larger datasets.",
        "On three proteomes, median elapsed times were 275.31 seconds for OrthoHMM1, 20.57 for OrthoHMM2-Seq "
        "and 41.42 for OrthoHMM2-Phy. Initial search medians were 272.93, 13.50 and 13.26 seconds, respectively.",
    ),
    "figS3_robustness": (
        "Family-level uncertainty on OrthoBench",
        "A, OrthoHMM2-Phy minus OrthoFinder-Phy, with nominal 95% percentile intervals from 20,000 paired "
        "resamples of 70 reference groups. The F1 interval includes zero. B, Each point represents one family. "
        "Weighted F1 is not the mean of family F1 scores. C, Recalculating weighted F1 without each family "
        "in turn reversed the ranking only for RefOG025. Both methods recovered its 78 pairs, but OrthoFinder-Phy "
        "added 624 extra pairs. This sensitivity analysis leaves the primary scores unchanged. The intervals "
        "do not account for prior tuning on OrthoBench.",
        "OrthoHMM2-Phy had higher precision and lower recall. The F1 difference was +1.37 percentage points "
        "(95% interval -4.50 to +7.92). It led in 23 families, tied in 10 and trailed in 37. Excluding "
        "RefOG025 changed the weighted difference to -0.50 points.",
    ),
    "figS4_modes": (
        "Sequence-only versus phylogenetic F1",
        "A, The four proteins in Family0022538 yield four cross-species pairs by group membership and two after "
        "reconciliation. This example illustrates the output rules, not benchmark accuracy. B, F1 for each "
        "configuration. C, Phy minus Seq, calculated before rounding. OrthoHMM2-Phy includes family expansion "
        "and reconciliation. OrthoFinder-Seq uses the clustering checkpoint of OrthoFinder 3.1.5. On QfO, "
        "Seq uses group-derived pairs and Phy uses native pair predictions. The contrasts compare pipelines, "
        "not tree inference alone. TreeFam-A is supporting evidence and Three Kingdoms uses BUSCO markers.",
        "OrthoHMM2-Phy had higher F1 than OrthoHMM2-Seq on all five benchmarks. OrthoFinder-Phy had higher "
        "F1 on four, with a 0.09-point decrease on Three Kingdoms. Both tools showed their largest increase on VGNC.",
    ),
    "figS5_components": (
        "OrthoHMM2 component effects on F1",
        "A, All eight combinations retained the initial HMM search. B, Each comparison switches on the named "
        "component with the other two settings fixed. Lines and brackets show paired family bootstrap intervals "
        "with a 5% familywise error target and Bonferroni adjustment: 36 tests for OrthoBench (70 families, "
        "20,000 resamples) and 42 for SwissTrees (18 families, 100,000 resamples). The two benchmarks informed "
        "development. Expansion can alter tree estimation, and reconciliation also changes the output rules. "
        "These are conditional pipeline effects.",
        "Reconciliation raised estimated F1 in all four settings on both benchmarks. With both profile refinement "
        "and expansion enabled, the increase was 6.90 points on OrthoBench and 14.74 on SwissTrees. Every "
        "adjusted profile-refinement interval included zero.",
    ),
    "figS6_coverage": (
        "Coverage and functional similarity on QfO",
        "A, A protein counts once if it has at least one predicted partner in another species. Circles show "
        "the percentage across all 984,137 input proteins. Thin and thick lines show the range and middle 50% "
        "of coverage across 78 proteomes, not confidence intervals. Pair counts measure prediction volume. "
        "B-D, Overall protein coverage versus mean EC, GO and FAS similarity. Each mean is conditional on the "
        "pairs evaluated for that method and endpoint (Figure 5). Coverage is not reference recall, and higher "
        "conditional similarity does not establish greater accuracy.",
        "OrthoHMM2-Phy covered 572,780 proteins (58.20%) and OrthoFinder-Phy covered 734,817 (74.67%). "
        "OrthoHMM2-Phy had higher mean EC, GO and FAS similarity on its own evaluated pairs. OrthoFinder-Seq "
        "had the most pairs and the highest coverage.",
    ),
}


def export(out):
    methods, data = source.load()
    configure()
    out.mkdir(parents=True, exist_ok=False)
    for name, rows in data.items():
        with (out / f"{name}.tsv").open("x", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
    write_json(
        out / "supplement.json", {k: dict(title=t, caption=c, alt=a) for k, (t, c, a) in NOTES.items()}
    )
    for name, draw in zip(
        SIZES,
        (runtime, robustness, modes, components, lambda rows: coverage(rows, methods)),
        strict=True,
    ):
        fig = draw(data)
        _, caption, alt = NOTES[name]
        try:
            for ext, tag in (("pdf", "Subject"), ("svg", "Description"), ("png", "Description")):
                fig.savefig(out / f"{name}.{ext}", dpi=450, metadata={tag: alt})
            (out / f"{name}.caption.txt").write_text(caption + "\n")
            (out / f"{name}.alt.txt").write_text(alt + "\n")
        finally:
            plt.close(fig)
    write_json(
        out / "supplement_manifest.json",
        {
            "placed_width_pt": WIDTH,
            "heights_pt": SIZES,
            "versions": {k: version(k) for k in ("matplotlib", "numpy", "pypubfigs")},
            "sources": {str(p.relative_to(ROOT)): v for p, v in source.INPUTS.items()},
            "outputs": {p.name: sha256(p.read_bytes()).hexdigest() for p in sorted(out.iterdir())},
        },
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    export(parser.parse_args().output)
