"""Typeset the complete matched panel at the 500-point manuscript width."""

import argparse
import csv
from hashlib import sha256
from importlib.metadata import version
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Rectangle
from matplotlib.ticker import FormatStrFormatter
import numpy as np
from pypubfigs import friendly_pal

from build_hmm_frontier_manuscript import (
    ENDPOINTS,
    REVIEW_SNAPSHOT_SHA256,
    comparison_panel,
    write_json,
)
from figure_style import GRID, INK, NEUTRAL, configure
import illustrated_workflow as workflow
from matched_comparator_scores import load_matched_rows, write_score_tables


WIDTH = 500
ROOT = Path(__file__).resolve().parents[3]
SNAPSHOT = ROOT / "manuscript/hmm_frontier_20261020/assets_v4/analysis.json"
BUNDLE = ROOT / "benchmark_tools/results/matched_comparator_panel_final_20261219"
PRIMARY = ("OB", "VGNC", "SwissTrees")
BENCHMARK = {"OB": "OrthoBench", "TreeFam": "TreeFam-A", "TK": "Three Kingdoms"}
REFERENCE = Path(__file__).with_name("RefOG049.json")
PINS = {
    SNAPSHOT: REVIEW_SNAPSHOT_SHA256,
    BUNDLE / "ledger.json": "7a6398657cd2a13dae1dfd158cbdd903dc17ec029e56de7e63952dd70dac16fd",
    workflow.EXAMPLE: "4e36d0e247f955ca10d0d673986d5085b9dc4c4937f8afce33b8ae3476390038",
    REFERENCE: "5423a568f5826819bd809c79d961c3080a561606088d76d0a899b8ee46fd9703",
}
SIZES = {
    "fig1_workflow": 396,
    "fig2_orthobench": 494,
    "fig3_pareto": 530,
    "fig5_qfo": 530,
    "figS1_all_scores": 314,
}


def canvas(name):
    return plt.figure(figsize=(WIDTH / 72, SIZES[name] / 72))


def text(fig, x, top, label, size=8.5, **options):
    height = fig.get_figheight() * 72
    return fig.text(x / WIDTH, 1 - top / height, label, va="center", fontsize=size, **options)


def heading(fig, x, top, letter, title):
    text(fig, x, top, letter, 12, weight="bold")
    text(fig, x + 18, top, title, 10.7, weight="bold")


def axes(fig, x, top, width, height):
    h = fig.get_figheight() * 72
    ax = fig.add_axes([x / WIDTH, 1 - (top + height) / h, width / WIDTH, height / h])
    ax.set_axisbelow(True)
    ax.tick_params(labelsize=8, length=2.5, width=0.6, pad=3)
    return ax


def axis_label(ax, xlabel, ylabel):
    ax.set_xlabel(xlabel, fontsize=9, labelpad=3)
    ax.set_ylabel(ylabel, fontsize=9, labelpad=4)
    ax.grid(axis="y", color=GRID, lw=0.6)


def coordinates(methods, x, y=None):
    if y:
        return {m["short"]: (m["scores"][x], m["scores"][y]) for m in methods}
    return {
        m["short"]: tuple(float(m["diagnostics"][x][k]) for k in ("recall", "precision"))
        for m in methods
    }


def envelope(xy):
    return sorted(
        {
            a
            for a in xy.values()
            if not any(b != a and b[0] >= a[0] and b[1] >= a[1] for b in xy.values())
        }
    )


def scatter(ax, methods, xy, offsets, diameter=5.8):
    """Ring each frontier point in the view with its label. Never re-fit on a close-up."""
    frontier = envelope(xy)
    if len(frontier) > 1:
        ax.step(*zip(*frontier), where="pre", ls=(0, (3, 2)), color=NEUTRAL, lw=0.9, zorder=2)
    for m in methods:
        short = m["short"]
        x, y = xy[short]
        if not (ax.get_xlim()[0] <= x <= ax.get_xlim()[1] and ax.get_ylim()[0] <= y <= ax.get_ylim()[1]):
            continue
        if short in offsets and (x, y) in frontier:
            ax.scatter(x, y, marker="o", s=(diameter + 3.6) ** 2, fc="white", ec=INK, lw=0.7, zorder=3)
        ax.scatter(x, y, marker="o", s=diameter**2, fc=m["color"], ec=INK, lw=0.55, zorder=4)
        if short in offsets:
            dx, dy = offsets[short]
            arrow = None
            if abs(dx) >= 12 or abs(dy) >= 8:
                arrow = dict(arrowstyle="-", lw=0.55, color=NEUTRAL, shrinkA=1, shrinkB=diameter / 2 + 1)
            align = "center" if dx == 0 else "right" if dx < 0 else "left"
            ax.annotate(
                m["label"],
                (x, y),
                xytext=(dx, dy),
                textcoords="offset points",
                va="center",
                ha=align,
                fontsize=8.25,
                zorder=3,
                arrowprops=arrow,
            )


def group_example(fig, methods):
    example = json.loads(REFERENCE.read_text())
    reference = set(example["members"])
    # Keep the same left-to-right ordering of the ten reference proteins in all three views.
    order = sum(example["methods"]["OrthoHMM2-Phy"]["groups"], [])
    if set(order) != reference or len(order) != len(reference):
        raise ValueError("The group diagram requires full, nonoverlapping reference coverage")
    heading(fig, 4, 418, "C", f"How group membership changes pair recovery in {example['reference']}")
    colors = {m["label"]: m["color"] for m in methods}
    for i, name in enumerate(("Reference", "OrthoHMM2-Phy", "OrthoFinder-Phy")):
        x = 81 + 168 * i
        result = example["methods"].get(name)
        groups = [example["members"]] if result is None else result["groups"]
        color = colors.get(name, NEUTRAL)
        text(fig, x, 439, name, 9, ha="center", weight="bold")
        ax = axes(fig, x - 75, 446, 150, 25)
        ax.set_axis_off()
        ax.set(xlim=(0, 150), ylim=(25, 0))
        start = (150 - 11.5 * sum(map(len, groups)) - 10 * (len(groups) - 1)) / 2
        for group in groups:
            end = start + 11.5 * len(group)
            ax.plot([start, start, end, end], [14, 18, 18, 14], color=INK, lw=0.8)
            for j, gene in enumerate(
                sorted(group, key=lambda g: order.index(g) if g in reference else 10)
            ):
                mark = Circle(
                    (start + 11.5 * (j + 0.5), 8),
                    3.8,
                    fc=color if gene in reference else "white",
                    ec=INK,
                    lw=0.6 if gene in reference else 1.3,
                )
                mark.set_gid(name + "-" + gene)
                ax.add_patch(mark)
            start = end + 10
        label = (
            f"{len(reference)} proteins, {example['pairs']} pairs"
            if result is None
            else f"{result['recovered']} of {example['pairs']} pairs, {result['extra']} extra"
        )
        text(fig, x, 480, label, 8.8, ha="center")


def orthobench(methods):
    fig = canvas("fig2_orthobench")
    heading(fig, 4, 10, "A", "Group recovery on OrthoBench")
    ax = axes(fig, 96, 24, 390, 152)
    ranked = sorted(methods, key=lambda m: -m["scores"]["OB"])
    for i, m in enumerate(ranked):
        score = m["scores"]["OB"]
        ax.barh(i, score, height=0.55, color=m["color"], linewidth=0)
        ax.text(score + 0.012, i, f"{score:.4f}", va="center", fontsize=8.7)
    ax.set(
        yticks=range(len(ranked)),
        yticklabels=[m["label"] for m in ranked],
        xlim=(0, 0.86),
        xticks=np.arange(0, 0.81, 0.1),
        ylim=(len(ranked) - 0.5, -0.5),
    )
    ax.set_xlabel("Weighted group F1", fontsize=9, labelpad=3)
    ax.spines["left"].set_visible(False)
    ax.tick_params(axis="y", length=0, pad=7, labelsize=9)
    ax.grid(axis="x", color=GRID, lw=0.6)

    heading(fig, 4, 228, "B", "Precision and recall of group membership")
    ax = axes(fig, 47, 247, 420, 122)
    ax.set(
        xlim=(0, 1), ylim=(0.28, 1.04), xticks=np.arange(0, 1.01, 0.1), yticks=np.arange(0.3, 1.01, 0.1)
    )
    axis_label(ax, "Weighted recall", "Weighted precision")
    scatter(
        ax,
        methods,
        coordinates(methods, "OB"),
        {
            "FA": (-7, 0),
            "PO": (9, 0),
            "OM": (-7, 0),
            "SP": (-7, 0),
            "OH-S": (-9, 15),
            "OH-P": (9, 3),
            "HI": (-7, -3),
            "BR": (-10, -1),
            "OF-F": (9, 0),
            "OF-S": (9, 0),
        },
        6.8,
    )
    group_example(fig, methods)
    return fig


def difference(fig, methods):
    heading(fig, 4, 425, "D", "F1 difference on the joint frontier: OrthoHMM2-Phy minus OrthoFinder-Phy")
    first, second = [next(m for m in methods if m["short"] == tag) for tag in ("OH-P", "OF-F")]
    for x, m in zip((136, 224), (first, second)):
        text(fig, x, 446, m["label"], weight="bold", ha="center")
    text(fig, 393, 446, "Difference in F1", weight="bold", ha="center")
    ax = axes(fig, 300, 454, 180, 49)
    ax.set(xlim=(-0.11, 0.055), ylim=(2.5, -0.5), yticks=[], xticks=[-0.10, -0.05, 0, 0.05])
    ax.set_xticklabels(["-0.10", "-0.05", "0", "+0.05"])
    ax.axvline(0, color=NEUTRAL, lw=0.8)
    ax.spines["left"].set_visible(False)
    for i, key in enumerate(PRIMARY):
        y = 454 + (i + 0.5) * 49 / 3
        text(fig, 23, y, BENCHMARK.get(key, key))
        for x, m in zip((136, 224), (first, second)):
            text(fig, x, y, f"{m['scores'][key]:.4f}", ha="center")
        delta = first["scores"][key] - second["scores"][key]
        color = (first if delta > 0 else second)["color"]
        ax.plot([0, delta], [i, i], color=color, lw=1.8)
        ax.scatter(delta, i, s=32, color=color, ec=INK, lw=0.55, zorder=3)
        ax.annotate(
            f"{delta:+.4f}",
            (delta, i),
            xytext=(6 if delta >= 0 else -6, 0),
            ha="left" if delta >= 0 else "right",
            va="center",
            textcoords="offset points",
            fontsize=8.3,
        )


def pareto(methods):
    fig = canvas("fig3_pareto")
    offsets = [
        {
            "OH-S": (6, 0),
            "OH-P": (12, -5),
            "OF-F": (21, 1),
            "OF-S": (-6, 2),
            "FA": (6, 0),
            "HI": (-6, -12),
            "SP": (7, 0),
            "PO": (-7, -8),
            "OM": (-6, 0),
            "BR": (-6, -7),
        },
        {
            "OH-S": (20, -5),
            "OH-P": (12, -3),
            "OF-F": (21, 4),
            "OF-S": (-6, 2),
            "FA": (6, 0),
            "HI": (7, 0),
            "SP": (-6, 1),
            "PO": (-6, 0),
            "OM": (-6, 0),
            "BR": (-6, 2),
        },
        {
            "OH-S": (6, 0),
            "OH-P": (-6, 0),
            "OF-F": (12, 6),
            "OF-S": (6, 0),
            "FA": (-6, 0),
            "HI": (16, -6),
            "SP": (13, 0),
            "PO": (18, 0),
            "OM": (-6, 0),
            "BR": (15, 5),
        },
    ]
    for i, (a, b) in enumerate([("OB", "VGNC"), ("OB", "SwissTrees"), ("VGNC", "SwissTrees")]):
        y = 10 + i * 138
        heading(fig, 4, y, "ABC"[i], f"{BENCHMARK.get(a, a)} and {b}")
        ax = axes(fig, 47, y + 16, 352, 85)
        if a == "OB":
            ax.set(xlim=(0.25, 0.76), xticks=np.arange(0.3, 0.76, 0.05))
        else:
            ax.set(xlim=(0.1, 1.01), xticks=np.arange(0.1, 1.01, 0.1))
        if b == "VGNC":
            ax.set(ylim=(0.07, 1.08), yticks=np.arange(0.2, 1.01, 0.2))
        else:
            ax.set(ylim=(0.65, 0.87), yticks=np.arange(0.65, 0.87, 0.05))
        axis_label(ax, BENCHMARK.get(a, a) + " F1", b + " F1")
        scatter(ax, methods, coordinates(methods, a, b), offsets[i], 5.4)
    difference(fig, methods)
    return fig


# Main views label the points outside the close-up. Offsets are in print points.
CLOSEUPS = (
    (
        "VGNC",
        (0.80, 1.0, 0.974, 1.003),
        (0.80, 0.90, 1.0),
        (0.98, 0.99, 1.0),
        {"OH-S": (-12, 4), "OM": (-29, -5), "OF-S": (-8, 0)},
        {
            "OH-P": (8, 2),
            "FA": (-16, -9),
            "HI": (46, 9),
            "SP": (-8, -10),
            "OF-F": (19, 2),
            "BR": (33, -2),
            "PO": (-7, -2),
        },
    ),
    (
        "SwissTrees",
        (0.54, 0.81, 0.85, 0.975),
        (0.55, 0.65, 0.75),
        (0.85, 0.90, 0.95),
        {"OH-S": (-9, 4), "OF-S": (-8, -10)},
        {
            "OH-P": (41, 5),
            "BR": (44, -9),
            "OF-F": (16, 2),
            "PO": (6, 8),
            "HI": (-7, -4),
            "FA": (-8, -4),
            "OM": (-7, 1),
            "SP": (43, 0),
        },
    ),
    (
        "TreeFam",
        (0.42, 0.73, 0.84, 0.975),
        (0.45, 0.55, 0.65),
        (0.85, 0.90, 0.95),
        {"OH-S": (0, -17), "OF-S": (0, -27)},
        {
            "OH-P": (8, 5),
            "BR": (46, 5),
            "OF-F": (29, 3),
            "PO": (3, -10),
            "HI": (0, -18),
            "FA": (7, -2),
            "OM": (-9, 1),
            "SP": (42, -5),
        },
    ),
)


def conditional(fig, ranked):
    top, height = 371, 133
    text(fig, 4, 343, "Configuration", 9, weight="bold")
    for j, method in enumerate(ranked):
        y = top + height * (j + 0.5) / len(ranked)
        fig.add_artist(
            Circle(
                (8 / 72, fig.get_figheight() - y / 72),
                2.85 / 72,
                transform=fig.dpi_scale_trans,
                fc=method["color"],
                ec=INK,
                lw=0.55,
            )
        )
        text(fig, 16, y, method["label"], 8.3)
    scales = [
        ("EC", (0.73, 0.99), (0.75, 0.85, 0.95)),
        ("GO", (0.39, 0.51), (0.40, 0.45, 0.50)),
        ("FAS", (0.53, 0.87), (0.55, 0.70, 0.85)),
    ]
    for i, (k, limits, ticks) in enumerate(scales):
        x = 103 + 133 * i
        heading(fig, x, 343, "DEF"[i], k + " similarity")
        ax = axes(fig, x + 1, top, 66, height)
        ax.set(xlim=limits, xticks=ticks, ylim=(len(ranked) - 0.5, -0.5), yticks=[])
        ax.xaxis.set_major_formatter(FormatStrFormatter("%.2f"))
        ax.grid(axis="x", color=GRID, lw=0.6)
        ax.spines["left"].set_visible(False)
        text(fig, x + 33, 362, "Mean", ha="center", color=NEUTRAL, size=8)
        text(
            fig,
            x + 125,
            362,
            "Eligible pairs" if k == "FAS" else "Assessed pairs",
            color=NEUTRAL,
            ha="right",
            size=8,
        )
        for j, method in enumerate(ranked):
            mean = method["scores"][k]
            count = float(method["diagnostics"][k]["assessed_relations"])
            if not limits[0] < mean < limits[1] or not count.is_integer() or count <= 0:
                raise ValueError("Check the conditional axis and pair count")
            ax.scatter(mean, j, s=31, fc=method["color"], ec=INK, lw=0.5, zorder=3)
            text(fig, x + 125, top + height * (j + 0.5) / len(ranked), f"{count:,.0f}", 8, ha="right")


def qfo(methods):
    fig = canvas("fig5_qfo")
    for i, (key, window, ticks_x, ticks_y, outer, inner) in enumerate(CLOSEUPS):
        y = i * 105
        heading(fig, 4, y + 9, "ABC"[i], BENCHMARK.get(key, key))
        text(fig, 227, y + 9, "High-precision detail", 9.4, weight="bold")
        overview = axes(fig, 44, y + 22, 123, 63)
        overview.set(xlim=(0, 1.05), ylim=(0, 1.06), xticks=(0, 0.5, 1.0), yticks=(0, 0.5, 1.0))
        axis_label(overview, "Recall" if i == 2 else "", "Precision")
        xy = coordinates(methods, key)
        scatter(overview, methods, xy, outer, 4.4)
        zoom = axes(fig, 227, y + 22, 180, 63)
        zoom.set(xlim=window[:2], ylim=window[2:], xticks=ticks_x, yticks=ticks_y)
        axis_label(zoom, "Recall" if i == 2 else "", "")
        for axis in (zoom.xaxis, zoom.yaxis):
            axis.set_major_formatter(FormatStrFormatter("%.2f"))
        if set(inner) != {
            k for k, (a, b) in xy.items() if window[0] <= a <= window[1] and window[2] <= b <= window[3]
        }:
            raise ValueError(f"Stale label positions for {key}")
        if set(outer) != set(xy) - set(inner):
            raise ValueError("Label each method exactly once per reference")
        scatter(zoom, methods, xy, inner, 5.6)
    conditional(fig, sorted(methods, key=lambda m: -m["scores"]["OB"]))
    return fig


def heatmap(methods):
    fig = canvas("figS1_all_scores")
    ax = fig.add_axes([0, 0, 1, 1], xlim=(0, 500), ylim=(314, 0))
    ax.set_axis_off()
    cols = ["OB", "VGNC", "SwissTrees", "TreeFam", "TK", "EC", "GO", "FAS"]
    labels = ["OrthoBench", "VGNC", "SwissTrees", "TreeFam-A", "Three\nKingdoms", "EC", "GO", "FAS"]
    cmap = friendly_pal("cividis_eight", n=256, type="continuous")
    xs = [92 + i * 49 + (10 if i >= 5 else 0) for i in range(8)]
    for start, length, title in [(xs[0], 245, "Reference-based F1"), (xs[5], 147, "Conditional mean")]:
        text(fig, start + length / 2, 12, title, 10.5, ha="center", weight="bold")
        ax.plot([start, start + length], [23] * 2, color=NEUTRAL, lw=0.7)
    for x, label in zip(xs, labels):
        text(fig, x + 24.5, 39, label, 8.2, ha="center")
    for i, method in enumerate(sorted(methods, key=lambda m: -m["scores"]["OB"])):
        y = 56 + 21 * i
        text(fig, 85, y + 10.5, method["label"], 8.7, ha="right")
        for key, x in zip(cols, xs):
            value = method["scores"][key]
            color = cmap[min(255, int(256 * value))]
            rgb = matplotlib.colors.to_rgb(color)
            linear = [c / 12.92 if c <= 0.04045 else ((c + 0.055) / 1.055) ** 2.4 for c in rgb]
            lum = np.dot(linear, [0.2126, 0.7152, 0.0722])
            ax.add_patch(Rectangle((x, y), 49, 21, fc=color, ec="white", lw=0.6))
            text(
                fig,
                x + 24.5,
                y + 10.5,
                f"{value:.4f}",
                8.9,
                ha="center",
                color="white" if lum < 0.179 else "black",
            )
    text(fig, 168, 288, "Endpoint value", ha="right")
    for j, color in enumerate(cmap):
        ax.add_patch(Rectangle((182 + j * 0.75, 284), 0.8, 8, fc=color, lw=0))
    for tick in range(5):
        text(fig, 182 + 48 * tick, 302, f"{tick / 4:.2f}", 8, ha="center")
    return fig


def checked_panel():
    # Label positions and the two biological examples are specific to this frozen comparison.
    for path, digest in PINS.items():
        if sha256(path.read_bytes()).hexdigest() != digest:
            raise ValueError(f"Figure input changed: {path.name}")
    extras, manifest = load_matched_rows(BUNDLE / "ledger.json")
    if any(r["status"] != "validated" for r in manifest["runs"]):
        raise ValueError("The illustrated panel requires six verified runs")
    panel = comparison_panel(json.loads(SNAPSHOT.read_text()), extras)
    with (BUNDLE / "pareto_membership.tsv").open() as stream:
        observed = list(csv.DictReader(stream, delimiter="\t"))
    expected = [(scope, r) for scope, rows in panel["pareto"].items() for r in rows]
    for row, (scope, r) in zip(observed, expected, strict=True):
        if (
            scope != row["scope"]
            or r["key"] != row["key"]
            or str(r["nondominated"]) != row["nondominated"]
            or r["dominators"] != json.loads(row["dominators"])
            or r["objectives"] != json.loads(row["objectives"])
        ):
            raise ValueError("Different Pareto membership in the archive")
    names = {m["key"]: m["short"] for m in panel["methods"]}
    joint = {names[r["key"]] for r in panel["pareto"]["primary_three_F1"] if r["nondominated"]}
    if joint != {"OH-P", "OF-F"}:
        raise ValueError("Revisit the two-method contrast in Figure 3D")
    return panel["methods"]


def descriptions(methods):
    phy, finder = [next(m for m in methods if m["short"] == tag) for tag in ("OH-P", "OF-F")]
    delta = [phy["scores"][k] - finder["scores"][k] for k in PRIMARY]
    workflow_caption = (
        "A, Both modes search for homologs with hidden Markov models (HMMs), cluster hits and "
        "recruit proteins using family profiles. HMM similarity alone does not establish orthology. "
        "OrthoHMM2-Phy also expands candidate families and reconciles gene trees with an inferred "
        "species tree. B, OrthoHMM2-Seq grouped four proteins from two species. Bars show protein "
        "lengths in amino acids (aa). C, The reconciled "
        "tree separates the proteins into two groups, each containing one ortholog pair. "
        "Branch lengths and species drawings are schematic. This family comes from the OrthoBench "
        "inputs but is outside the 70 scored reference groups."
    )
    group_caption = (
        "A, Weighted F1 for ten configurations across 70 reference groups in 12 proteomes. "
        "B, Weighted precision and recall. Rings mark nondominated configurations. "
        "Dashed steps connect them. "
        "C, Unweighted counts for RefOG049. Each bracket marks one group. Filled circles "
        "represent reference proteins. Splitting the group loses 16 pairs. Adding one protein "
        "(open circle) introduces ten extra pairs."
    )
    methods_note = (
        "Seq denotes sequence-only inference and Phy includes phylogenetic inference. "
        "OrthoFinder-Seq is the clustering checkpoint of OrthoFinder 3.1.5. OrthoFinder-Phy "
        "is the full pipeline. Hieranoid 2 used a supplied guide tree. Scoring retained "
        "overlapping memberships in Broccoli 1.2 and counted each direct pair once per "
        "eligible reference family. Other tools were SonicParanoid 2.0.9, ProteinOrtho 6.3.6, "
        "FastOMA 0.3.5 and OrthoMCL 1.4."
    )
    captions = {
        "fig1_workflow": workflow_caption,
        "fig2_orthobench": group_caption + "\n" + methods_note,
        "fig3_pareto": (
            "A-C, Rings mark the Pareto frontier for each pair of benchmarks. Dashed steps "
            "connect adjacent frontier points. Axis ranges differ. D, Only OrthoHMM2-Phy "
            "and OrthoFinder-Phy are nondominated across all three F1 scores together. "
            "Differences use unrounded scores. OrthoHMM2-Phy leads on OrthoBench, whereas "
            "OrthoFinder-Phy leads on VGNC and SwissTrees. These are point estimates, not "
            "tests of statistical significance."
        ),
        "fig5_qfo": (
            "A-C, Precision and recall on 78 proteomes from QfO 2020_04. Each right panel "
            "enlarges the high-precision region. Rings mark nondominated configurations beside "
            "their labels. Dashed steps connect them. TreeFam-A provides supporting evidence. "
            "Broccoli reports native "
            "cross-species pairs. Hieranoid 2 pairs come from each species pair's last common "
            "ancestor in the supplied guide tree. D-F, Conditional means use different scales "
            "and pair populations. FAS counts eligible pairs, not just scored pairs. Higher "
            "means need not imply more accurate orthology inference."
        ),
        "figS1_all_scores": (
            "Rows follow OrthoBench F1 rank. The first five columns report F1. TreeFam-A "
            "provides supporting evidence and Three Kingdoms tests only BUSCO markers. "
            "The final three columns report conditional means for different pair populations. "
            "The shared color scale represents numerical values, not a common measure of accuracy."
        ),
    }
    alt = {
        "fig1_workflow": (
            "Both paths start with HMM search and profile recruitment. In Family0022538, "
            "one four-protein group splits at a duplication into C1 with E1 and C2 with E2. "
            "The two Ciona proteins have 201 and 214 amino acids and the two Caenorhabditis "
            "proteins have 181 and 402. Blue segments show occupied columns in the alignment."
        ),
        "fig2_orthobench": (
            f"OrthoHMM2-Phy ranks first by OrthoBench F1 ({phy['scores']['OB']:.4f}) and "
            f"OrthoFinder-Phy second ({finder['scores']['OB']:.4f}). The former has higher "
            "precision but lower recall. In RefOG049 the two methods recover 29 and 45 of "
            "45 reference pairs, respectively, with zero and ten extra pairs."
        ),
        "fig3_pareto": (
            "OrthoHMM2-Phy and OrthoFinder-Phy share the frontier when OrthoBench is paired "
            "with either QfO reference. Only OrthoFinder-Phy is on the VGNC and SwissTrees "
            f"frontier. OrthoHMM2-Phy minus OrthoFinder-Phy F1: OrthoBench {delta[0]:+.4f}, "
            f"VGNC {delta[1]:+.4f}, SwissTrees {delta[2]:+.4f}."
        ),
        "fig5_qfo": (
            "Ten configurations have different precision and recall across three QfO references. "
            "OrthoHMM2-Phy has higher precision and lower recall than OrthoFinder-Phy on each. "
            "The functional panels pair each conditional mean with its population. OrthoHMM2-Phy "
            "has the highest EC and GO means, whereas ProteinOrtho has the highest FAS mean."
        ),
        "figS1_all_scores": (
            "Heatmap of ten configurations by eight endpoints, with all 80 values printed. "
            "The highest F1 belongs to OrthoHMM2-Phy on OrthoBench, OrthoFinder-Phy on VGNC, "
            "SwissTrees and TreeFam-A, and SonicParanoid on Three Kingdoms."
        ),
    }
    return captions, alt


def export(output):
    methods = checked_panel()
    configure()
    output.mkdir(parents=True, exist_ok=False)
    write_score_tables(output, methods, ENDPOINTS)
    for name in ("review_endpoint_scores.tsv", "benchmark_precision_recall_f1.tsv"):
        if (output / name).read_bytes() != (BUNDLE / name).read_bytes():
            raise ValueError(f"Score drift in {name}")
    captions, alt = descriptions(methods)
    write_json(output / "captions.json", captions)
    write_json(output / "alt.json", alt)
    plots = {
        "fig1_workflow": lambda _: workflow.draw(canvas("fig1_workflow"), heading),
        "fig2_orthobench": orthobench,
        "fig3_pareto": pareto,
        "fig5_qfo": qfo,
        "figS1_all_scores": heatmap,
    }
    for key, draw in plots.items():
        fig = draw(methods)
        try:
            for suffix in ("pdf", "svg", "png"):
                meta = {"pdf": "Subject", "svg": "Description", "png": "Description"}
                fig.savefig(output / f"{key}.{suffix}", dpi=450, metadata={meta[suffix]: alt[key]})
            for name, body in (("caption", captions[key]), ("alt", alt[key])):
                (output / f"{key}.{name}.txt").write_text(body + "\n", encoding="utf-8")
        finally:
            plt.close(fig)
    write_json(
        output / "figure_manifest.json",
        {
            "versions": {k: version(k) for k in ["matplotlib", "numpy", "pypubfigs"]},
            "placed_width_pt": WIDTH,
            "sources": {str(p.relative_to(ROOT)): v for p, v in PINS.items()},
            "outputs": {p.name: sha256(p.read_bytes()).hexdigest() for p in sorted(output.iterdir())},
        },
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True, help="Fresh proof directory")
    export(parser.parse_args().output)
