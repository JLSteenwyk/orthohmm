import gzip
import importlib
import json
from pathlib import Path
import shutil

import pytest


ROOT = Path(__file__).resolve().parents[1]
REVIEW = ROOT / "manuscript/hmm_frontier_20261201_supplemental_timing/figure_style_review_20261201"
BUNDLE = ROOT / "benchmark_tools/results/matched_comparator_panel_20261212"
SNAPSHOT = ROOT / "manuscript/hmm_frontier_20261020/assets_v4/analysis.json"


@pytest.fixture
def paper(monkeypatch):
    pytest.importorskip("pypubfigs")
    monkeypatch.syspath_prepend(str(REVIEW))
    return importlib.import_module("build_hmm_frontier_manuscript")


def test_portable_readback_and_pending_gate(paper, tmp_path):
    bundle = tmp_path / "relocated"
    shutil.copytree(BUNDLE, bundle)
    path = bundle / "ledger.json"
    extras, manifest = paper.load_matched_rows(path)
    source = json.loads(SNAPSHOT.read_text())
    data = paper.comparison_panel(source, extras)
    data["matched_comparator_runs"] = manifest
    assert len(data["methods"]) == 10
    assert all(method["marker"] == "o" for method in data["methods"])
    assert len({m["color"] for m in data["methods"]}) == 10
    assert paper.matched_captions(data) == json.loads((bundle / "matched_figure_captions.json").read_text())
    paper.write_score_tables(tmp_path, data["methods"], paper.ENDPOINTS)
    for name in ("review_endpoint_scores.tsv", "benchmark_precision_recall_f1.tsv"):
        assert (tmp_path / name).read_bytes() == (bundle / name).read_bytes()

    # An in-progress QfO run must not enter the primary frontier or a final export.
    row = next(r for r in manifest["runs"] if r["method"] == "hieranoid" and r["dataset"] == "QfO")
    row.update(status="pending", reason="awaiting assessment")
    row.pop("receipt", None)
    manifest.pop("sources")
    path.write_text(json.dumps(manifest))
    extras, _ = paper.load_matched_rows(path)
    pending = paper.comparison_panel(source, extras)
    assert all(m["key"] != "hieranoid" for m in pending["pareto"]["primary_three_F1"])
    assert extras[1]["scores"]["VGNC"] is None
    with pytest.raises(ValueError, match="all six"):
        paper.export(source, tmp_path / "figures", path, require_terminal=True)
    assert not (tmp_path / "figures").exists()

    record = next(r["receipt"] for r in manifest["runs"] if "receipt" in r)
    (bundle / record["path"]).write_bytes(gzip.compress(b"{}"))
    with pytest.raises(ValueError, match="Changed score receipt"):
        paper.load_matched_rows(path)


@pytest.mark.parametrize("name", ["pareto_plot", "qfo"])
def test_insets_do_not_cover_observations(paper, name):
    extras, manifest = paper.load_matched_rows(BUNDLE / "ledger.json")
    data = paper.comparison_panel(json.loads(SNAPSHOT.read_text()), extras)
    data["matched_comparator_runs"] = manifest
    fig = getattr(paper, name)(data)
    try:
        fig.canvas.draw()
        assert sum(len(ax.child_axes) for ax in fig.axes) == 3
        for ax in fig.axes:
            for inset in ax.child_axes:
                bounds = inset.get_tightbbox(fig.canvas.get_renderer())
                for collection in ax.collections:
                    for x, y in collection.get_offsets():
                        assert not bounds.contains(*ax.transData.transform((x, y)))
    finally:
        paper.plt.close(fig)
