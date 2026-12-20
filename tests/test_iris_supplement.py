"""Check the plotted units, ordering, and controls in the illustrated supplement."""

from copy import deepcopy
from hashlib import sha256
import importlib
import json
from pathlib import Path
from statistics import median

import pytest


ROOT = Path(__file__).resolve().parents[1]
REVIEW = ROOT / "manuscript/hmm_frontier_20261201_supplemental_timing/figure_style_review_20261201"


@pytest.fixture(scope="module")
def supplement():
    pytest.importorskip("pypubfigs")
    with pytest.MonkeyPatch.context() as mp:
        mp.syspath_prepend(str(REVIEW))
        yield importlib.import_module("build_iris_supplement")


@pytest.fixture(scope="module")
def records(supplement):
    return supplement.source.load()


@pytest.fixture
def paper(supplement):
    previous = set(supplement.plt.get_fignums())
    yield supplement
    for f in set(supplement.plt.get_fignums()) - previous:
        supplement.plt.close(f)


def test_measured_repeats_and_medians(paper, records):
    _, data = records
    bars = paper.runtime(data).axes
    assert len(data["repeats"]) == 9
    for ax, key in zip(bars, ["elapsed", "search"], strict=True):
        for rect, label in zip(ax.patches, paper.source.TIMING.values(), strict=True):
            vals = [row[key] for row in data["repeats"] if row["method"] == label]
            assert len(vals) == 3
            assert rect.get_x() == 0
            assert rect.get_width() == pytest.approx(median(vals))


def test_family_sensitivity_and_weighting(paper, records):
    _, data = records
    intervals = data["intervals"]
    assert intervals[0]["lower"] < 0 < intervals[0]["upper"]
    assert intervals[1]["lower"] > 0 and intervals[2]["upper"] < 0
    rows = data["families"]
    assert len(rows) == 70
    assert sum(row["delta"] > 0 for row in rows) == 23
    assert sum(row["delta"] < 0 for row in rows) == 37
    (influential,) = [r for r in rows if r["without"] < 0]
    assert influential["family"] == "RefOG025"
    assert (influential["hmm_extra"], influential["finder_extra"]) == (0, 624)
    assert influential["without"] == pytest.approx(-0.50414220428)
    assert median(r["delta"] for r in rows) < 0 < intervals[0]["delta"]
    a, b, c = paper.robustness(data).axes
    ordered = sorted(rows, key=lambda r: r["delta"])
    for j, (mark, row) in enumerate(zip(b.collections, ordered, strict=True), 1):
        assert tuple(mark.get_offsets()[0]) == (j, row["delta"])
    for mark, row in zip(c.collections, ordered, strict=True):
        assert tuple(mark.get_offsets()[0]) == (int(row["family"][-3:]), row["without"])


def test_direction_of_mode_contrasts(paper, records):
    methods, data = records
    seq, phy, *slopes = paper.modes(data).axes
    assert [len(ax.lines) for ax in (seq, phy)] == [4, 2]
    for row, ax in zip(data["modes"], slopes, strict=True):
        k = paper.source.COMPARISONS[row["benchmark"]]
        a, b = [methods[row["tool"] + suffix]["scores"][k] for suffix in ("-Seq", "-Phy")]
        assert tuple(ax.lines[0].get_ydata()) == (a, b)
        assert row["delta"] == pytest.approx(100 * (b - a))
    assert [(r["tool"], r["benchmark"]) for r in data["modes"] if r["delta"] < 0] == [
        ("OrthoFinder", "Three Kingdoms")
    ]


def test_component_intervals_and_single_switches(paper, records):
    _, data = records
    cells = {row["cell"]: row for row in data["cells"]}
    assert len(cells) == 8 and len(data["effects"]) == 12
    for ax, key in zip(paper.components(data).axes, ("OB", "SwissTrees"), strict=True):
        for mark, row in zip(ax.lines[1:], data["effects"], strict=True):
            a, b = cells[row["off"]], cells[row["on"]]
            assert sorted(b[k] - a[k] for k in ("profile", "expansion", "reconciliation")) == [0, 0, 1]
            assert row[key + "_delta"] == pytest.approx(100 * (b[key] - a[key]))
            lo, hi = mark.get_xdata()
            assert (lo, hi) == (row[key + "_lower"], row[key + "_upper"])
            if row["factor"] == "Profile refinement":
                assert lo <= 0 <= hi


def test_coverage_denominators_and_reordered_points(paper, records):
    methods, data = records
    coverage = data["coverage"]
    assert len(data["proteomes"]) == 780
    assert len(coverage) == 10
    assert [r["proteins"] for r in coverage] == sorted((r["proteins"] for r in coverage), reverse=True)
    for r in coverage:
        rows = [p for p in data["proteomes"] if p["method"] == r["method"]]
        assert len({p["proteome"] for p in rows}) == 78
        assert sum(p["total"] for p in rows) == 984137
        assert sum(p["covered"] for p in rows) == r["proteins"]
        assert r["coverage"] == pytest.approx(100 * r["proteins"] / 984137)
        assert r["pairs"] == int(
            float(methods[r["method"]]["diagnostics"]["FAS"]["assessed_relations"])
        )
    fig = paper.coverage(data, dict(reversed(list(methods.items()))))
    for ax, key in zip(fig.axes[1:], ("EC", "GO", "FAS"), strict=True):
        points = {
            label.get_text(): tuple(mark.get_offsets()[0])
            for label, mark in zip(ax.texts, ax.collections, strict=True)
        }
        assert points == {r["method"]: (r["coverage"], r[key]) for r in coverage}


def test_reject_changed_population(paper, records):
    methods, _ = records
    report = json.loads((REVIEW / "qfo_pair_coverage.json").read_text())
    report["methods"]["broccoli"]["by_proteome"][0] -= 1
    with pytest.raises(ValueError, match="population"):
        paper.source.coverage(report, methods)


def test_drop_of_a_mode_reverses_signed_effect(paper, records):
    methods, data = records
    local = deepcopy(methods)
    local["OrthoHMM2-Phy"]["scores"]["OB"] = local["OrthoHMM2-Seq"]["scores"]["OB"] - 0.01
    changed = paper.source.mode_comparison(local)
    assert data["modes"][0]["delta"] > 0
    assert changed[0]["delta"] == pytest.approx(-1)
    assert changed[1:] == data["modes"][1:]


def test_pair_recount_marks_both_ends_only_once(tmp_path):
    from benchmark_tools.measure_iris_qfo_coverage import measure

    owners = {b"a": "one", b"b": "two", b"c": "two", b"d": "three"}
    path = tmp_path / "example.tsv"
    raw = b"a\tb\na\tc\n"
    path.write_bytes(raw)
    rec = dict(path=str(path), sha256=sha256(raw).hexdigest())
    assert measure(rec, owners, 2) == {"one": 1, "two": 2}
    with pytest.raises(ValueError, match="count or hash"):
        measure(rec, owners, 3)
    path.write_bytes(b"b\tc\n")
    with pytest.raises(ValueError, match="Same-species"):
        measure(rec, owners, 1)
