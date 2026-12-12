"""Export original manuscript figures from the completed HMM campaign.

The snapshot plotting mode uses NumPy, Matplotlib and pypubfigs, not raw proteomes
or the repository's historical scientific runners.
"""

import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
from statistics import median
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.lines import Line2D
from matplotlib.patches import FancyArrowPatch, Rectangle
from matplotlib.ticker import LogLocator, EngFormatter
import numpy as np
from pypubfigs import friendly_pal

from figure_style import HMM, INK, NEUTRAL, SOFTWARE_NAMES, configure, method_color, style
from matched_comparator_scores import DATASETS, load_matched_rows, write_score_tables


ARCHIVE = "benchmark_tools/results/hmm_campaign_final_20261020"
TIMING = "benchmark_tools/results/threadripper_shared_panel_snapshot_20261004_v27/panel.json"
REVIEW_SNAPSHOT_SHA256 = "b5a92d35b8786e0aed3c8a9467f4276176baed38f304ad747faee41b9941a468"
PINS = {
    ARCHIVE + "/summary.json": "d6b6a0d43d661db6c5822b625abc576cc8cb1f094c6a304729f7b5d69eedd47d",
    ARCHIVE + "/scores.tsv": "4862010db93cf45cc6e9c1894e232d9cef709736ee6152b730a36fe1758eceb1",
    ARCHIVE + "/endpoint_diagnostics.tsv": "2be9fa4bfbd1589798261d8d7e00659729e8e400a77ff3efc14bc0d993df2468",
    TIMING: "1a586d5d85262267ddfbdd4fccc43a2d43208dae5b028368964d710d2b587187",
}
ENDPOINTS = {
    "OB": "OrthoBench: OrthoBench F1", "VGNC": "QfO: VGNC F",
    "SwissTrees": "QfO: SwissTrees F", "TreeFam": "QfO: TreeFam-A F",
    "EC": "QfO: EC", "GO": "QfO: GO", "FAS": "QfO: FAS",
    "TK": "ThreeKingdoms: Three Kingdoms F1",
}
PRIMARY = ("OB", "VGNC", "SwissTrees")
ALL_F1 = (*PRIMARY, "TreeFam", "TK")
REVIEW_METHODS = ("OH-S", "OH-P", "OF-F", "OF-S", "SP", "PO", "FA", "OM")
METHODS = (
    ("profile_weighting:none", "OrthoHMM2 canonical", "OH-C", "#0072B2", "o"),
    ("profile_weighting:henikoff", "OrthoHMM2 Henikoff", "OH-W", "#117733", ">"),
    ("profile_weighting:henikoff_cluster", "OrthoHMM2 clustered Henikoff", "OH-N", "#44AA99", "<"),
    ("projection_recovery:projection_off", "OrthoHMM2 projection repair", "OH-R", "#882255", "h"),
    ("orthohmm_high_sensitivity", "OrthoHMM2 sensitive (retained)", "OH-S", "#56B4E9", "D"),
    ("orthohmm_phylogeny_satellite_v2", "OrthoHMM2 phylogeny (retained)", "OH-P", "#009E73", "s"),
    ("orthofinder_3_1_5_full", "OrthoFinder 3.1.5 full", "OF-F", "#D55E00", "^"),
    ("orthofinder_3_1_5_sequence_only", "OrthoFinder sequence checkpoint", "OF-S", "#E69F00", "v"),
    ("sonicparanoid_2_0_9", "SonicParanoid 2.0.9", "SP", "#CC79A7", "P"),
    ("proteinortho_6_3_6", "ProteinOrtho 6.3.6", "PO", "#666666", "X"),
    ("fastoma_0_3_5", "FastOMA 0.3.5", "FA", "#332288", "d"),
    ("orthomcl_1_4", "OrthoMCL 1.4", "OM", "#111111", "*"),
)


def record(path):
    path = Path(path)
    data = path.read_bytes()
    return dict(path=str(path), bytes=len(data), sha256=hashlib.sha256(data).hexdigest())


def write_json(path, value):
    with Path(path).open("x") as stream:
        json.dump(value, stream, indent=2, sort_keys=True, allow_nan=False)
        stream.write("\n")


def number(value):
    if value is None or value == "NA":
        return None
    result = float(value)
    if not math.isfinite(result):
        raise ValueError("Nonfinite plotted evidence")
    return result


def dominates(left, right, directions):
    if len(left) != len(right) or len(left) != len(directions) or not directions:
        raise ValueError("Dominance requires equal nonempty dimensions")
    if any(d not in (1, -1) for d in directions):
        raise ValueError("Directions must be +1 (maximize) or -1 (minimize)")
    if any(number(v) is None for v in (*left, *right)):
        raise ValueError("Missing objectives cannot participate in dominance")
    differences = [(float(a) - float(b)) * d for a, b, d in zip(left, right, directions)]
    return all(v >= 0 for v in differences) and any(v > 0 for v in differences)


def frontier(methods, objectives):
    keys = [m["key"] for m in methods]
    if len(keys) != len(set(keys)) or not objectives or len(set(objectives)) != len(objectives):
        raise ValueError("Unique method identities and objectives required")
    vectors = []
    for method in methods:
        try:
            vector = [number(method["scores"][k]) for k in objectives]
        except KeyError as error:
            raise ValueError("Incomplete objective vector") from error
        if any(v is None for v in vector):
            raise ValueError("Incomplete objective vector")
        vectors.append(vector)
    result = []
    for i, method in enumerate(methods):
        dominators = [other["key"] for j, other in enumerate(methods)
                      if i != j and dominates(vectors[j], vectors[i], [1] * len(objectives))]
        result.append(dict(key=method["key"], objectives=list(objectives),
                           nondominated=not dominators, dominators=dominators))
    return result


def uncertainty_row(label, values):
    intervals = {k: values[k] for k in ("paired_percentile_ci", "bonferroni_percentile_ci")}
    if any(len(v) != 2 or not all(math.isfinite(x) for x in v) or v[0] > v[1]
           for v in intervals.values()):
        raise ValueError("Invalid original uncertainty interval")
    return dict(label=label, difference=values["difference_percentage_points"], **intervals)


def validate_timing(panel):
    rows = panel["runs"]
    if len(rows) != 27 or len({r["index"] for r in rows}) != 27:
        raise ValueError("Timing panel must retain all 27 identities")
    if (sum(r["comparative_timing_eligible"] is True for r in rows) != 24
            or sum(r["resources"] is not None for r in rows) != 25):
        raise ValueError("Retain 24 eligible and 25 measured attempts")
    for row in rows:
        if row["resources"] is None:
            if row["comparative_timing_eligible"] or row["status"] != "reviewed_pre_native_abort":
                raise ValueError("Missing resources cannot be an eligible observation")
        elif any(number(v) is None or number(v) <= 0 for v in row["resources"].values()):
            raise ValueError("Measured resources must be finite and positive")
    for cell in panel["cells"]:
        selected = [r for r in rows if (r["method"], r["proteomes"]) == (cell["method"], cell["proteomes"])]
        eligible = [r for r in selected if r["comparative_timing_eligible"]]
        if len(selected) != 3 or len(eligible) != cell["eligible_repeats"]:
            raise ValueError("Changed timing-cell coverage")
        for metric, summary in cell["resources"].items():
            expected = None
            if len(eligible) == 3:
                values = [r["resources"][metric] for r in eligible]
                expected = dict(median=median(values), minimum=min(values), maximum=max(values))
            if summary != expected:
                raise ValueError("Cell summaries require exactly three eligible repeats")


def collect(repo):
    repo = repo.resolve()
    refs = []
    for path, digest in PINS.items():
        ref = record(repo / path)
        if ref["sha256"] != digest:
            raise ValueError("Changed admitted input: " + path)
        refs.append(ref)
    source = json.loads((repo / ARCHIVE / "summary.json").read_text())
    if (source["configurations"] != 29 or source["endpoint_slots"] != 232
            or source["scored_endpoint_observations"] != 125 or source["defaults_promoted"]):
        raise ValueError("Require the complete unchanged campaign")
    rows = list(csv.DictReader((repo / ARCHIVE / "endpoint_diagnostics.tsv").open(), delimiter="\t"))
    index = {(r["method"], r["dataset"] + ": " + r["endpoint"]): r for r in rows}
    if len(rows) != 232 or len(index) != 232:
        raise ValueError("Incomplete or duplicate diagnostics")
    originals = {m["key"]: m for m in [*source["context"], *source["methods"]]}
    baseline = originals["profile_weighting:none"]["scores"]
    aliases = ("canonical_collection:canonical", "projection_recovery:legacy_off")
    if any(originals[k]["scores"] != baseline for k in aliases):
        raise ValueError("Repeated canonical controls no longer match")
    methods = []
    for key, label, short, color, marker in METHODS:
        original = originals[key]
        if set(original["scores"]) != set(ENDPOINTS.values()):
            raise ValueError("A main configuration lacks a complete vector")
        method = dict(key=key, label=label, short=short, color=color, marker=marker,
                      scores={}, diagnostics={}, evidence=original["status"])
        for endpoint, name in ENDPOINTS.items():
            value = original["scores"][name]
            diag = index[key, name]
            if number(diag["score"]) != value or not 0 <= value <= 1:
                raise ValueError("Plot/diagnostic score ownership mismatch")
            method["scores"][endpoint] = value
            method["diagnostics"][endpoint] = {k: diag[k] for k in (
                "precision", "recall", "assessed_relations", "numeric_scored_pairs",
                "semantics", "native_genes", "native_species", "reference_gene_coverage")}
            if endpoint in ALL_F1:
                for k in ("precision", "recall"):
                    n = number(diag[k])
                    if n is None or not 0 <= n <= 1:
                        raise ValueError("Reference endpoint requires recorded precision/recall")
        methods.append(method)
    # This existing reader checks the complete frozen timing inventory and summaries.
    sys.path.insert(0, str(repo))
    from benchmark_tools.results.plot_shared_prepared_resources_20261004 import validate
    from benchmark_tools.prepare_ob_candidate_neighborhood import check
    timing = json.loads((repo / TIMING).read_text())
    validate(timing)
    validate_timing(timing)
    for ref in [timing["source"], timing["plan"], *timing["evidence"]]:
        check(ref)
    if timing["reviewed_attempts"] != 27 or timing["eligible_attempts"] != 24:
        raise ValueError("Require the complete final descriptive resource panel")
    standalone = []
    for key, label in (("henikoff", "Henikoff"), ("henikoff_cluster", "Clustered Henikoff")):
        standalone.append(uncertainty_row(label, source["uncertainty"]["weighting"]["comparisons"][key]["metrics"]["f_score"]))
    standalone.append(uncertainty_row("Projection repair", source["uncertainty"]["projection_recovery"]["versus_legacy"]["comparisons"]["projection_off"]["metrics"]["f_score"]))
    interaction = []
    for contrast in source["interaction_uncertainty"]["contrasts"]:
        candidate = contrast["candidate"]
        values = contrast["result"]["comparisons"][candidate]["metrics"]["f_score"]
        interaction.append(uncertainty_row(candidate + " vs " + contrast["control"], values))
    scopes = {"primary_three_F1": list(PRIMARY), "all_five_F1": list(ALL_F1)}
    scopes.update({"pair_" + a + "_" + b: [a, b] for a, b in (
        ("OB", "VGNC"), ("OB", "SwissTrees"), ("VGNC", "SwissTrees"))})
    return dict(schema_version=1, status="descriptive_posthoc_manuscript_analysis",
        methods=methods, sources=refs, collapsed_aliases={"profile_weighting:none": list(aliases)},
        all_scores_tsv=(repo / ARCHIVE / "scores.tsv").read_text(),
        endpoint_names=ENDPOINTS, scopes=scopes,
        pareto={key: frontier(methods, objectives) for key, objectives in scopes.items()},
        timing={k: timing[k] for k in ("runs", "cells", "planned_attempts", "reviewed_attempts",
            "resource_reviewed_attempts", "pre_native_aborted_indices",
            "eligible_attempts", "excluded_attempts", "primary_scopes", "execution_scope",
            "uncontended_timing", "scientific_timings_admitted", "limitations")},
        uncertainty=dict(standalone=standalone, interaction=interaction, replicates=100000,
            scope="Original phase-specific paired/Bonferroni intervals; development-exposed, not campaign-wide or independent confirmation."),
        defaults_promoted=False, independent_confirmation_established=False,
        limitations=["Point-estimate dominance is not statistical superiority.",
            "Functional means use different conditional populations and are excluded from accuracy frontiers.",
            "Timing revisions differ from current experimental configurations; no joint accuracy-runtime frontier.",
            "TreeFam supporting; Three Kingdoms limited marker co-membership, not genome-wide orthology truth."])


def setup():
    configure()


def legend(fig, methods, bottom=.02):
    handles = [Line2D([], [], marker="o", markerfacecolor=method_color(m["short"]),
                      markeredgecolor=INK, markeredgewidth=.55, linestyle="none",
                      markersize=7, label=SOFTWARE_NAMES[m["short"]]) for m in methods]
    fig.legend(handles=handles, loc="lower center", bbox_to_anchor=(.5, bottom),
               frameon=False, ncol=5 if len(methods) > 8 else 4,
               columnspacing=1.45, handletextpad=.45)


def point(ax, method, x, y, **kwargs):
    ax.scatter(x, y, marker="o", color=method_color(method["short"]),
               s=60, edgecolors=INK, linewidths=.5, zorder=5, **kwargs)


def front_line(ax, methods, coordinates):
    selected = []
    for method in methods:
        x, y = coordinates(method)
        if not any(dominates(coordinates(other), (x, y), (1, 1)) for other in methods):
            selected.append((x, y))
    selected = sorted(set(selected))
    if len(selected) > 1:
        ax.step(*zip(*selected), where="pre", color="#444444", linestyle="--", linewidth=.9, zorder=2)


def detail(ax, methods, coordinates, window, bounds):
    """Magnify a crowded region without moving points or refitting the frontier."""
    x0, x1, y0, y1 = window
    ax.add_patch(Rectangle((x0, y0), x1 - x0, y1 - y0, fill=False,
                           edgecolor=NEUTRAL, linewidth=.7))
    zoom = ax.inset_axes(bounds, zorder=6)
    for method in methods:
        x, y = coordinates(method)
        if x0 <= x <= x1 and y0 <= y <= y1:
            point(zoom, method, x, y)
    front_line(zoom, methods, coordinates)
    zoom.set(xlim=(x0, x1), ylim=(y0, y1), xticks=(x0, x1), yticks=(y0, y1))
    zoom.tick_params(labelsize=10, length=2, pad=2)
    for spine in zoom.spines.values():
        spine.set_visible(True)
        spine.set_color(NEUTRAL)


def workflow(data):
    fig, ax = plt.subplots(figsize=(11.3, 3.0))
    ax.set(xlim=(0, 12), ylim=(2.8, 5.75))
    ax.axis("off")

    def arrow(start, end, color=NEUTRAL):
        ax.add_patch(FancyArrowPatch(start, end, arrowstyle="-|>",
                                    mutation_scale=12, color=color, linewidth=1.1))

    for x, label in ((.9, "Protein\nsequences"), (3.15, "HMM homology\nsearch"),
                     (5.75, "Seed families +\nprofile recruitment"),
                     (9.85, SOFTWARE_NAMES["OH-S"] + "\nOrthogroups")):
        ax.text(x, 4.94, label, ha="center", va="center", weight="bold")
    for start, end in ((1.63, 2.22), (4.07, 4.76), (6.9, 8.65)):
        arrow((start, 4.94), (end, 4.94))
    ax.text(.1, 3.62, SOFTWARE_NAMES["OH-P"], color=HMM, weight="bold")
    for x, label in ((5.75, "Expand candidate\nfamilies"), (8.45, "Infer trees +\nreconcile"),
                     (11, "Refined groups +\northolog pairs")):
        ax.text(x, 3.56, label, ha="center", va="center", color=HMM, weight="bold")
    arrow((5.75, 4.52), (5.75, 3.98), HMM)
    arrow((6.78, 3.56), (7.53, 3.56), HMM)
    arrow((9.27, 3.56), (10.05, 3.56), HMM)
    fig.subplots_adjust(left=.035, right=.975, top=.98, bottom=.03)
    return fig


def orthobench(data):
    methods = [m for m in data["methods"] if m["scores"]["OB"] is not None]
    ranked = sorted(methods, key=lambda method: method["scores"]["OB"], reverse=True)
    fig, axes = plt.subplots(1, 2, figsize=(11.3, 5.9), gridspec_kw={"width_ratios": [1.06, 1]})
    for i, m in enumerate(ranked):
        score = m["scores"]["OB"]
        axes[0].barh(i, score, color=method_color(m["short"]), height=.58)
        axes[0].text(score + .018, i, f"{score:.4f}", va="center", fontsize=11)
    for m in methods:
        point(axes[1], m, number(m["diagnostics"]["OB"]["recall"]), number(m["diagnostics"]["OB"]["precision"]))
    axes[0].set(yticks=range(len(ranked)), yticklabels=[SOFTWARE_NAMES[m["short"]] for m in ranked],
        xlim=(0, max(.93, ranked[0]["scores"]["OB"] + .11)), xlabel="Weighted group F1")
    axes[0].set_title("A  Group recovery", loc="left")
    axes[0].spines["left"].set_visible(False)
    axes[0].tick_params(axis="y", length=0)
    axes[0].invert_yaxis()
    front_line(axes[1], methods, lambda m: (number(m["diagnostics"]["OB"]["recall"]), number(m["diagnostics"]["OB"]["precision"])))
    axes[1].set(xlim=(0, 1.02), ylim=(0, 1.02), xlabel="Weighted recall", ylabel="Weighted precision")
    axes[1].set_title("B  Precision vs. recall", loc="left")
    style(axes[0], "x")
    style(axes[1])
    legend(fig, methods)
    fig.subplots_adjust(left=.18, right=.975, top=.91, bottom=.24, wspace=.32)
    return fig


def pareto_plot(data):
    methods = data["methods"]
    fig, axes = plt.subplots(1, 3, figsize=(11.3, 4.4))
    windows = {"A": (.64, .76, .88, 1.), "B": (.64, .76, .80, .87),
               "C": (.88, 1., .76, .87)}
    for ax, (a, b), letter in zip(axes, (("OB", "VGNC"), ("OB", "SwissTrees"), ("VGNC", "SwissTrees")), "ABC"):
        present = [m for m in methods if m["scores"][a] is not None and m["scores"][b] is not None]
        for m in present: point(ax, m, m["scores"][a], m["scores"][b])
        front_line(ax, present, lambda m: (m["scores"][a], m["scores"][b]))
        ax.set(xlim=(0, 1.02), ylim=(0, 1.02), xlabel=a + " F1", ylabel=b + " F1")
        ax.set_title(letter + "  " + a + " vs. " + b, loc="left")
        style(ax)
        if "matched_comparator_runs" in data:
            detail(ax, present, lambda m: (m["scores"][a], m["scores"][b]),
                   windows[letter], (.18, .28 if letter == "A" else .19, .66, .31))
    legend(fig, [m for m in methods if sum(m["scores"][key] is not None for key in PRIMARY) >= 2])
    fig.subplots_adjust(left=.08, right=.98, top=.86, bottom=.27, wspace=.40)
    return fig


def resources(data):
    fig, axes = plt.subplots(1, 3, figsize=(11.3, 4.8))
    panel = data["timing"]
    mapping = (("orthohmm_high_sensitivity", "OH-S"), ("orthohmm_satellite_v2", "OH-P"), ("orthofinder_3_1_5_full", "OF-F"))
    metrics = (("wall_seconds", 60, "A  Elapsed time", "Minutes"),
        ("cpu_seconds", 3600, "B  CPU use", "CPU-hours"),
        ("peak_memory_bytes", 1024 ** 3, "C  Peak memory", "GiB"))
    for ax, (metric, divisor, title, ylabel) in zip(axes, metrics):
        for index, (key, short) in enumerate(mapping):
            color = method_color(short)
            for sizeindex, size in enumerate((4, 8, 12)):
                x = sizeindex + (index - 1) * .24
                for row in panel["runs"]:
                    if (row["method"] != key or row["proteomes"] != size
                            or row["resources"] is None or row["resources"][metric] is None):
                        continue
                    eligible = row["comparative_timing_eligible"]
                    ax.scatter(x + (row["repeat"] - 1) * .045, row["resources"][metric] / divisor,
                               marker="o", facecolors=color if eligible else "none",
                               edgecolors=INK if eligible else NEUTRAL, linewidths=.55,
                               s=36, zorder=4)
                cell = next(c for c in panel["cells"] if c["method"] == key and c["proteomes"] == size)
                summary = cell["resources"][metric]
                if summary is not None:
                    ax.plot([x, x], [summary["minimum"] / divisor, summary["maximum"] / divisor], color=color, linewidth=1.4)
                    ax.plot([x - .06, x + .06], [summary["median"] / divisor] * 2, color=color, linewidth=2)
        ax.set(xticks=(0, 1, 2), xticklabels=(4, 8, 12), ylabel=ylabel, xlim=(-.5, 2.5), ylim=(0, None))
        ax.set_title(title, loc="left")
        style(ax)
    fig.supxlabel("Complete proteomes", y=.17)
    handles = [Line2D([], [], marker="o", markerfacecolor=method_color(short),
                      markeredgecolor=INK, markeredgewidth=.55, linestyle="none",
                      label=SOFTWARE_NAMES[short]) for _, short in mapping]
    handles.append(Line2D([], [], marker="o", markerfacecolor="none", markeredgecolor=NEUTRAL,
                          linestyle="none", label="Excluded attempt"))
    fig.legend(handles=handles, loc="lower center", bbox_to_anchor=(.5, .045), ncol=4,
               frameon=False, columnspacing=1.25, handletextpad=.35)
    fig.subplots_adjust(left=.085, right=.98, top=.85, bottom=.26, wspace=.38)
    return fig


def qfo(data):
    methods = data["methods"]
    matched = "matched_comparator_runs" in data
    fig, axes = plt.subplots(2, 3, figsize=(11.3, 7.4), sharey=False if matched else "row")
    windows = {"A": (.89, 1., .975, 1.), "B": (.65, .80, .85, .97),
               "C": (.60, .72, .90, .97)}
    for ax, endpoint, letter in zip(axes[0], ("VGNC", "SwissTrees", "TreeFam"), "ABC"):
        present = [m for m in methods if m["scores"][endpoint] is not None]
        for m in present:
            d = m["diagnostics"][endpoint]
            point(ax, m, number(d["recall"]), number(d["precision"]))
        front_line(ax, present, lambda m: (number(m["diagnostics"][endpoint]["recall"]), number(m["diagnostics"][endpoint]["precision"])))
        ax.set(xlim=(0, 1.03), ylim=(0, 1.03))
        ax.set_title(letter + "  " + ("TreeFam-A" if endpoint == "TreeFam" else endpoint), loc="left")
        style(ax)
        if matched:
            detail(ax, present, lambda m: (number(m["diagnostics"][endpoint]["recall"]),
                                         number(m["diagnostics"][endpoint]["precision"])),
                   windows[letter], (.19, .19, .55, .39))
            ax.tick_params(labelleft=letter == "A")
    for ax, endpoint, letter in zip(axes[1], ("EC", "GO", "FAS"), "DEF"):
        for m in methods:
            if m["scores"][endpoint] is None:
                continue
            count = number(m["diagnostics"][endpoint]["assessed_relations"])
            if count is None or count <= 0:
                raise ValueError("Functional plot requires an explicit assessed/eligible population")
            point(ax, m, count, m["scores"][endpoint])
        ax.set_xscale("log")
        ax.set_xlabel("Eligible pair pool" if endpoint == "FAS" else "Assessed relations")
        if matched:
            ax.margins(x=.08, y=.12)
            ax.xaxis.set_major_locator(LogLocator(base=10, subs=(1, 2, 5)))
            ax.xaxis.set_major_formatter(EngFormatter(sep=""))
        else:
            ax.set_ylim(0, 1.03)
        ax.set_title(letter + "  " + endpoint, loc="left")
        style(ax)
    axes[0, 0].set_ylabel("Precision")
    axes[0, 1].set_xlabel("Recall")
    axes[1, 0].set_ylabel("Conditional mean similarity")
    legend(fig, [m for m in methods if any(m["scores"][k] is not None for k in
                                         ("VGNC", "SwissTrees", "TreeFam", "EC", "GO", "FAS"))])
    fig.subplots_adjust(left=.085, right=.98, top=.93, bottom=.18, hspace=.43,
                        wspace=.29 if matched else .23)
    return fig


def heatmap(data):
    methods = data["methods"]
    matrix = np.array([[m["scores"][k] for k in ENDPOINTS] for m in methods], dtype=float)
    fig, ax = plt.subplots(figsize=(11.3, 6.5))
    palette = friendly_pal("cividis_eight", n=256, type="continuous")
    cmap = LinearSegmentedColormap.from_list("pypubfigs_cividis", palette)
    cmap.set_bad("#ededed")
    image = ax.imshow(matrix, cmap=cmap, vmin=0, vmax=1, aspect="auto")
    for i in range(len(methods)):
        for j in range(8):
            if np.isnan(matrix[i, j]):
                ax.text(j, i, "NA", va="center", ha="center", fontsize=11, color=NEUTRAL)
                continue
            rgb = cmap(matrix[i, j])[:3]
            linear = [c / 12.92 if c <= .04045 else ((c + .055) / 1.055) ** 2.4 for c in rgb]
            luminance = sum(v*w for v, w in zip(linear, (.2126, .7152, .0722)))
            ax.text(j, i, f"{matrix[i, j]:.4f}", ha="center", va="center",
                    fontsize=11, color="white" if luminance < .179 else "black")
    ax.set(xticks=range(8), xticklabels=("OB\nF1", "VGNC\nF1", "SwissTrees\nF1", "TreeFam-A\nF1", "EC\nmean", "GO\nmean", "FAS\nmean", "TK\nF1"),
           yticks=range(len(methods)), yticklabels=[SOFTWARE_NAMES[m["short"]] for m in methods])
    ax.xaxis.tick_top()
    ax.tick_params(length=0, pad=8)
    for spine in ax.spines.values():
        spine.set_visible(False)
    fig.colorbar(image, ax=ax, shrink=.82, label="Endpoint value")
    fig.subplots_adjust(left=.175, right=.93, bottom=.06, top=.87)
    return fig


def comparison_panel(data, extras=()):
    lookup = {m["short"]: m for m in data["methods"]}
    methods = [dict(lookup[key], label=SOFTWARE_NAMES[key], marker="o", color=method_color(key))
               for key in REVIEW_METHODS] + list(extras)
    return {**data, "methods": methods,
            "pareto": {scope: frontier(
                [m for m in methods if all(m["scores"][key] is not None for key in objectives)],
                objectives)
                       for scope, objectives in data["scopes"].items()}}


def matched_captions(data):
    methods = data["methods"]
    by_key = {m["key"]: SOFTWARE_NAMES[m["short"]] for m in methods}
    runs = data["matched_comparator_runs"]["runs"]
    has_pairs = {r["method"] for r in runs if r["dataset"] == "QfO" and r["status"] == "validated"}

    def describe_frontier(scope, objectives):
        rows = data["pareto"][scope]
        names = [by_key[row["key"]] for row in rows if row["nondominated"]]
        label = " and ".join(names) if len(names) <= 2 else ", ".join(names[:-1]) + ", and " + names[-1]
        if len(names) == 1:
            return f"Only {label} is nondominated for {objectives}."
        return f"{label} are nondominated for {objectives}."

    captions = {
        "fig2_orthobench": (
            f"A, Weighted group F1 for {sum(m['scores']['OB'] is not None for m in methods)} configurations "
            "on the 12-proteome OrthoBench dataset, ranked from highest to lowest. B, Weighted precision "
            "and recall. Dashed steps mark the Pareto frontier. OrthoHMM2-Phy has higher precision but "
            "lower recall than OrthoFinder-Phy. Seq denotes sequence-only inference and Phy includes "
            "phylogenetic inference. OrthoFinder-Seq is the clustering checkpoint before tree inference "
            "in OrthoFinder 3.1.5, whereas OrthoFinder-Phy is the full pipeline. Hieranoid 2 uses a "
            "supplied species guide tree. Scoring retained overlapping memberships in Broccoli 1.2 and "
            "counted each direct pair once per eligible reference family. The other methods were "
            "SonicParanoid 2.0.9, ProteinOrtho 6.3.6, FastOMA 0.3.5, and OrthoMCL 1.4."
        ),
        "fig3_pareto": (
            f"A-C, Pairwise comparisons of OrthoBench (OB), VGNC, and SwissTrees F1 for the "
            f"{len(data['pareto']['primary_three_F1'])} configurations with complete scores. "
            "Insets magnify the boxed regions. Dashed steps connect nondominated observations; "
            "intermediate points do not represent tested configurations. "
            + describe_frontier("primary_three_F1", "the three objectives considered together") + " "
            + describe_frontier("pair_VGNC_SwissTrees", "VGNC and SwissTrees alone") + " "
            "Frontier membership does not establish statistical superiority."
        ),
        "fig5_qfo": (
            "A-C, Precision and recall for VGNC, SwissTrees, and TreeFam-A (supporting) across 78 "
            "proteomes in QfO 2020_04. Dashed steps mark the Pareto frontiers. Insets magnify the "
            "boxed regions. D-F, Mean EC, GO, and FAS similarity conditional on the assessed or eligible "
            "pairs. Pair counts use a base-10 log scale, and the vertical scales differ among panels. "
            "The FAS pool includes eligible pairs, not just scored pairs. Differences in pair selection "
            "preclude interpreting higher means as evidence of greater orthology accuracy."
            + (" Broccoli reports native cross-species pairs." if "broccoli" in has_pairs else "")
            + (" Hieranoid 2 pairs were resolved at each species pair's last common ancestor in the "
               "supplied guide tree." if "hieranoid" in has_pairs else "")
        ),
        "figS1_all_scores": (
            f"Eight endpoints across {len(methods)} configurations. The common color scale shows "
            "numeric values from 0 to 1, not a common accuracy measure. EC, GO, and FAS are "
            "conditional means, not F1 scores. TreeFam-A is supporting evidence; Three Kingdoms "
            "(TK) evaluates a restricted marker reference."
        ),
    }
    captions["benchmark_scores"] = (
        f"The tables rank {len(methods)} configurations by F1 where available. OrthoBench reports "
        "weighted group metrics, QfO reports reference-pair metrics, and Three Kingdoms measures "
        "co-membership among BUSCO markers. EC, GO, and FAS are conditional means, not F1 scores."
    )
    missing = {key: [] for key in captions}
    for row in runs:
        if row["status"] == "validated":
            continue
        label = f"{by_key[row['method']]} on {row['dataset'].replace('ThreeKingdoms', 'Three Kingdoms')}"
        note = (f"Results for {label} are pending." if row["status"] == "pending"
                else f"Results for {label} are unavailable: {row['reason']}")
        if row.get("recovery_attempts"):
            note += " Recovery: " + "; ".join(row["recovery_attempts"])
        for key in ("figS1_all_scores", "benchmark_scores"):
            missing[key].append("NA: " + note)
        endpoints = DATASETS[row["dataset"]]
        if "OB" in endpoints:
            missing["fig2_orthobench"].append(note)
        if "OB" in endpoints or "VGNC" in endpoints:
            missing["fig3_pareto"].append(note)
        if "VGNC" in endpoints:
            missing["fig5_qfo"].append(note)
    return {key: caption + (" " + " ".join(missing[key]) if missing[key] else "")
            for key, caption in captions.items()}


def export(data, output, matched_ledger=None, require_terminal=False):
    if output.exists():
        raise FileExistsError("Use a fresh output directory; preserve previous figure attempts")
    if len(data["methods"]) != 12 or len({m["key"] for m in data["methods"]}) != 12:
        raise ValueError("Require the complete fixed 12-configuration panel")
    for key, objectives in data["scopes"].items():
        if frontier(data["methods"], objectives) != data["pareto"][key]:
            raise ValueError("Snapshot frontier differs from exact recomputation")
    validate_timing(data["timing"])
    extras, manifest = load_matched_rows(matched_ledger) if matched_ledger else ([], None)
    if require_terminal and (not manifest or any(r["status"] == "pending" for r in manifest["runs"])):
        raise ValueError("Final export requires all six matched runs to be resolved")
    data = comparison_panel(data, extras)
    if manifest:
        data["matched_comparator_runs"] = manifest
        data["sources"] = [*data["sources"], *manifest["sources"]]
    setup(); output.mkdir(parents=True)
    write_json(output / "analysis.json", data)
    if manifest:
        write_score_tables(output, data["methods"], ENDPOINTS)
        write_json(output / "matched_figure_captions.json", matched_captions(data))
    with (output / "scores_all_29.tsv").open("x") as stream:
        stream.write(data["all_scores_tsv"])
    with (output / "pareto_membership.tsv").open("x", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=("scope", "key", "objectives", "nondominated", "dominators"),
                                delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for scope, values in data["pareto"].items():
            for row in values:
                writer.writerow({"scope": scope, **row, "objectives": json.dumps(row["objectives"]), "dominators": json.dumps(row["dominators"])})
    with (output / "plot_coordinates.tsv").open("x", newline="") as stream:
        columns = ("key", "short", "endpoint", "score", "precision", "recall", "assessed_relations", "numeric_scored_pairs", "semantics")
        writer = csv.DictWriter(stream, fieldnames=columns, delimiter="\t", extrasaction="ignore"); writer.writeheader()
        for m in data["methods"]:
            for endpoint in ENDPOINTS:
                writer.writerow(dict(key=m["key"], short=m["short"], endpoint=endpoint, score=m["scores"][endpoint], **m["diagnostics"][endpoint]))
    with (output / "timing_attempts.tsv").open("x", newline="") as stream:
        columns = ("index", "job_id", "method", "proteomes", "repeat", "status", "comparative_timing_eligible", "wall_seconds", "cpu_seconds", "peak_memory_bytes")
        writer = csv.DictWriter(stream, fieldnames=columns, delimiter="\t", extrasaction="ignore"); writer.writeheader()
        for row in data["timing"]["runs"]:
            writer.writerow({**row, **(row["resources"] or {})})
    figures = (("fig1_workflow", workflow), ("fig2_orthobench", orthobench),
        ("fig3_pareto", pareto_plot), ("fig4_resources", resources), ("fig5_qfo", qfo),
        ("figS1_all_scores", heatmap))
    for name, draw in figures:
        fig = draw(data)
        try:
            for extension in ("png", "pdf", "svg"):
                fig.savefig(output / (name + "." + extension), dpi=300)
        finally:
            plt.close(fig)
    refs = [record(p) for p in sorted(output.iterdir()) if p.is_file()]
    write_json(output / "build_manifest.json", dict(status="review_figures_and_restricted_frontiers_exported",
        builder=record(__file__), sources=data["sources"], outputs=refs,
        numpy_version=np.__version__, matplotlib_version=matplotlib.__version__,
        scope="No new inference, scoring, resampling or default promotion; rendered layout review is separate."))
    return output


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--repo", type=Path)
    source.add_argument("--snapshot", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--matched-ledger", type=Path)
    parser.add_argument("--require-terminal", action="store_true")
    args = parser.parse_args()
    if args.snapshot:
        snapshot = record(args.snapshot.resolve())
        if args.matched_ledger and snapshot["sha256"] != REVIEW_SNAPSHOT_SHA256:
            raise ValueError("Matched review requires the pinned pre-expansion snapshot")
        data = json.loads(args.snapshot.read_text())
        data["sources"].append(snapshot)
    else:
        data = collect(args.repo)
    export(data, args.output, args.matched_ledger, args.require_terminal)
    exported = json.loads((args.output / "analysis.json").read_text())
    print(json.dumps({"output": str(args.output), "primary_frontier": [
        r["key"] for r in exported["pareto"]["primary_three_F1"] if r["nondominated"]]}))
