"""Check the illustrated draft against its portable records, without the raw runs."""

from collections import Counter
import csv
import importlib
from itertools import combinations
import json
from pathlib import Path

import pytest


ROOT = Path(__file__).resolve().parents[1]
REVIEW = ROOT / "manuscript/hmm_frontier_20261201_supplemental_timing/figure_style_review_20261201"


@pytest.fixture
def paper(monkeypatch):
    pytest.importorskip("pypubfigs")
    monkeypatch.syspath_prepend(str(REVIEW))
    module = importlib.import_module("build_iris_figures")
    previous = set(module.plt.get_fignums())
    yield module
    for figure in set(module.plt.get_fignums()) - previous:
        module.plt.close(figure)


def test_tree_tips_reproduce_lengths_and_alignment_mask(paper):
    record, tips = paper.workflow.family()
    assert record["scored_reference_members"] == 0
    assert record["alignment_columns"] == 463
    assert [(t["label"], t["length"]) for t in tips] == [
        ("C1", 201),
        ("E1", 181),
        ("C2", 214),
        ("E2", 402),
    ]
    fig = paper.workflow.draw(paper.canvas("fig1_workflow"), paper.heading)
    bars = [p for p in fig.axes[0].patches if isinstance(p, paper.Rectangle)]
    assert [b.get_width() / 0.224 for b in bars[:4]] == pytest.approx([201, 214, 181, 402])
    for y, tip in zip([296, 316, 341, 361], tips, strict=True):
        spans = [
            [round((b.get_x() - 132) * 463 / 271), round((b.get_x() + b.get_width() - 132) * 463 / 271)]
            for b in bars[4:]
            if b.get_y() + b.get_height() / 2 == y
        ]
        assert spans == tip["aligned_intervals"]
        assert sum(b - a for a, b in spans) == tip["length"]


def test_reject_changed_family_before_export(paper, tmp_path, monkeypatch):
    path = tmp_path / paper.workflow.EXAMPLE.name
    data = json.loads(paper.workflow.EXAMPLE.read_text())
    next(iter(data["proteins"].values()))["length"] += 1
    path.write_text(json.dumps(data))
    monkeypatch.setattr(paper.workflow, "EXAMPLE", path)
    with pytest.raises(ValueError, match="Alignment mask"):
        paper.workflow.family()
    monkeypatch.setattr(paper, "PINS", {path: paper.PINS[REVIEW / path.name]})
    with pytest.raises(ValueError, match="Figure input changed"):
        paper.export(tmp_path / "out")
    assert not (tmp_path / "out").exists()


def check_points(axes, methods, expected):
    """One label and one ring per nondominated point, even across two views."""
    labels = Counter()
    rings = Counter()
    names = {m["color"].lower(): m["label"] for m in methods}
    from matplotlib.colors import to_hex

    for ax in axes:
        labels.update(t.get_text() for t in ax.texts)
        visible = {}
        for mark in ax.collections:
            (xy,) = mark.get_offsets()
            (color,) = mark.get_facecolors()
            if to_hex(color) == "#ffffff":
                rings[tuple(xy)] += 1
            else:
                visible[names[to_hex(color)]] = tuple(xy)
        assert visible == {
            m: (x, y)
            for m, (x, y) in expected.items()
            if ax.get_xlim()[0] <= x <= ax.get_xlim()[1] and ax.get_ylim()[0] <= y <= ax.get_ylim()[1]
        }
    assert labels == Counter(expected.keys())
    assert rings == Counter(
        (x, y)
        for x, y in expected.values()
        if not any((a > x and b >= y) or (a >= x and b > y) for a, b in expected.values())
    )


def test_orthobench_rank_and_example_counts(paper):
    methods = paper.checked_panel()
    ranked = sorted(methods, key=lambda m: -m["scores"]["OB"])
    a, b, ref, hmm, finder = paper.orthobench(methods).axes
    assert [t.get_text() for t in a.get_yticklabels()] == [m["label"] for m in ranked]
    assert [r.get_width() for r in a.patches] == [m["scores"]["OB"] for m in ranked]
    with (paper.BUNDLE / "benchmark_precision_recall_f1.tsv").open() as f:
        points = {
            r["Configuration"]: (float(r["Recall"]), float(r["Precision"]))
            for r in csv.DictReader(f, delimiter="\t")
            if r["Benchmark"] == "OrthoBench"
        }
    check_points([b], methods, points)
    record = json.loads(paper.REFERENCE.read_text())
    members = set(record["members"])
    expected = set(combinations(sorted(members), 2))
    assert len(ref.patches) == len(members) == 10
    assert len(expected) == record["pairs"] == 45
    for ax, name in [(hmm, "OrthoHMM2-Phy"), (finder, "OrthoFinder-Phy")]:
        example = record["methods"][name]
        groups = example["groups"]
        pairs = {p for g in groups for p in combinations(sorted(g), 2) if members.intersection(p)}
        assert len(expected & pairs) == example["recovered"]
        assert len(expected - pairs) == example["missed"]
        assert len(pairs - expected) == example["extra"]
        assert len(ax.lines) == len(groups)
        assert {p.get_gid() for p in ax.patches} == {name + "-" + gene for g in groups for gene in g}
        assert sum(p.get_facecolor()[:3] == (1.0, 1.0, 1.0) for p in ax.patches) == len(ax.patches) - 10


def test_pareto_panels_and_signed_contrasts(paper):
    methods = paper.checked_panel()
    a, b, c, d = paper.pareto(methods).axes
    scores = {m["label"]: m["scores"] for m in methods}
    for ax, (x, y) in zip([a, b, c], combinations(paper.PRIMARY, 2), strict=True):
        check_points([ax], methods, {name: (s[x], s[y]) for name, s in scores.items()})
    for i, key in enumerate(paper.PRIMARY):
        delta = scores["OrthoHMM2-Phy"][key] - scores["OrthoFinder-Phy"][key]
        assert tuple(d.collections[i].get_offsets()[0]) == (delta, i)
        assert d.texts[i].get_text() == f"{delta:+.4f}"


def test_qfo_windows_means_and_denominators(paper):
    methods = sorted(paper.checked_panel(), key=lambda m: -m["scores"]["OB"])
    fig = paper.qfo(methods)
    for i, key in enumerate(("VGNC", "SwissTrees", "TreeFam")):
        coords = {
            m["label"]: tuple(float(m["diagnostics"][key][v]) for v in ("recall", "precision"))
            for m in methods
        }
        check_points(fig.axes[2 * i : 2 * i + 2], methods, coords)
    counts = []
    for ax, key in zip(fig.axes[6:], ("EC", "GO", "FAS"), strict=True):
        assert len(ax.collections) == len(methods)
        for i, m in enumerate(methods):
            assert tuple(ax.collections[i].get_offsets()[0]) == (m["scores"][key], i)
            counts.append(f"{float(m['diagnostics'][key]['assessed_relations']):,.0f}")
    assert [t.get_text() for t in fig.texts if "," in t.get_text()] == counts


def test_all_eighty_scores_in_print_order(paper):
    methods = paper.checked_panel()
    fig = paper.heatmap(methods)
    labels = [
        t.get_text() for t in fig.texts if t.get_text().startswith("0.") and len(t.get_text()) == 6
    ]
    keys = ("OB", "VGNC", "SwissTrees", "TreeFam", "TK", "EC", "GO", "FAS")
    assert len(labels) == 80
    assert labels == [
        f"{m['scores'][k]:.4f}" for m in sorted(methods, key=lambda m: -m["scores"]["OB"]) for k in keys
    ]
