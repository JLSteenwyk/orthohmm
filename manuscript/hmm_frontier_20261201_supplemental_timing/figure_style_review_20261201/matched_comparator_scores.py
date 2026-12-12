"""Read validated matched-run receipts without altering the frozen comparison."""

import csv
import gzip
from hashlib import sha256
import json
from math import isclose, isfinite
from pathlib import Path

from figure_style import SOFTWARE_NAMES, method_color


METHODS = {"broccoli": "BR", "hieranoid": "HI"}
DATASETS = {"OrthoBench": ("OB",), "QfO": ("VGNC", "SwissTrees", "TreeFam", "EC", "GO", "FAS"),
            "ThreeKingdoms": ("TK",)}
TABLES = {"OB": "OrthoBench", "VGNC": "QfO VGNC", "SwissTrees": "QfO SwissTrees",
          "TreeFam": "QfO TreeFam-A (supporting)", "TK": "Three Kingdoms (supplementary)"}


def record(path):
    payload = path.read_bytes()
    return {"path": str(path), "sha256": sha256(payload).hexdigest(), "bytes": len(payload)}


def unit(value):
    if isinstance(value, bool) or not isinstance(value, (float, int)) or not 0 <= value <= 1:
        raise ValueError(f"Not a unit-interval score: {value!r}")
    return value


def validate_f1(f1, precision, recall):
    f1, precision, recall = (unit(v) for v in (f1, precision, recall))
    expected = 2 * precision * recall / (precision + recall) if precision + recall else 0
    if not isclose(f1, expected, abs_tol=1e-10, rel_tol=0):
        raise ValueError("Receipt F1 differs from the harmonic mean")
    return f1, precision, recall


def group_score(receipt, dataset):
    if receipt["dataset"] != dataset or len(receipt["baseline_parity"]) != 8:
        raise ValueError("Require matched group dataset with all eight baseline checks")
    s = receipt["scores"]
    f1, precision, recall = validate_f1(s["f1"], s["precision"], s["recall"])
    return {DATASETS[dataset][0]: (f1, dict(precision=precision, recall=recall,
            semantics="distinct direct group co-membership pairs"))}


def qfo_scores(receipt, method, scoring_job):
    stage = receipt["stage"]
    if (receipt["method"] != method or str(receipt["job_id"]) != str(scoring_job)
            or not 0 < stage["mapped_pairs"] == stage["unique_pairs"] <= stage["raw_pairs"]
            or stage["raw_pairs"] - stage["unique_pairs"] != stage["duplicate_pairs"]):
        raise ValueError("Wrong scoring job, comparator, or QfO pair population")
    assessment = receipt["assessment"]
    participant = f"matched_2020_{method}"
    if assessment["participant"] != participant or stage["participant"] != participant:
        raise ValueError("Wrong matched QfO participant")
    values = {}
    endpoints = assessment["endpoints"]
    if set(endpoints) != {"VGNC", "SwissTrees", "TreeFam-A", "EC", "GO", "FAS"}:
        raise ValueError("Incomplete QfO assessment")
    semantics = "native cross-species pairs" if method == "broccoli" else "guide-tree LCA pairs"
    for key, entry in endpoints.items():
        native = entry["native_participant"]
        name = "TreeFam" if key == "TreeFam-A" else key
        if name in TABLES:
            if (entry["axes"]["x_axis"], entry["axes"]["y_axis"]) != ("TPR", "PPV"):
                raise ValueError("Expected recall and precision axes")
            f1, precision, recall = validate_f1(entry["score"], native["metric_y"], native["metric_x"])
            values[name] = f1, dict(precision=precision, recall=recall, semantics=semantics)
        else:
            count = native["metric_x"]
            if not isfinite(count) or count <= 0:
                raise ValueError("Functional endpoint lacks a positive assessed or eligible population")
            score = unit(entry["score"])
            if score != native["metric_y"] or entry["axes"]["x_axis"] != "NR_ORTHOLOGS":
                raise ValueError("Functional endpoint differs from its native assessment")
            values[name] = score, dict(assessed_relations=count, semantics=semantics)
    return values


def read_receipt(ledger, item, portable):
    source = item["receipt"]
    path = Path(source["path"])
    if portable:
        if str(path) != f"{item['method']}-{item['dataset']}.json.gz":
            raise ValueError("Expected a local, method-specific receipt filename")
        path = ledger.parent / path
        payload = gzip.decompress(path.read_bytes())
    else:
        payload = path.read_bytes()
    if len(payload) != source["bytes"] or sha256(payload).hexdigest() != source["sha256"]:
        raise ValueError(f"Changed score receipt: {path}")
    return json.loads(payload), record(path.resolve())


def load_matched_rows(path):
    manifest = json.loads(path.read_text())
    portable = manifest.get("receipt_format") == "relative-gzip-uncompressed-sha256"
    rows = manifest["runs"]
    if len(rows) != 6 or {(r["method"], r["dataset"]) for r in rows} != {
        (method, dataset) for method in METHODS for dataset in DATASETS
    }:
        raise ValueError("The matched ledger must account for exactly six runs")
    sources = [record(path.resolve()), record(Path(__file__).resolve())]
    methods = []
    for method, short in METHODS.items():
        scores, diagnostics = {}, {}
        for item in (r for r in rows if r["method"] == method):
            dataset, status = item["dataset"], item["status"]
            if status == "validated":
                receipt, actual = read_receipt(path, item, portable)
                sources.append(actual)
                pairs = (qfo_scores(receipt, method, item["scoring_job"])
                         if dataset == "QfO" else group_score(receipt, dataset))
            elif status in {"pending", "unavailable"}:
                if item.get("receipt") or not item.get("reason"):
                    raise ValueError("Unscored run must have a reason and no receipt")
                if status == "unavailable" and not item.get("recovery_attempts"):
                    raise ValueError("An unavailable outcome needs explicit recovery evidence")
                pairs = {key: (None, {"semantics": status, "reason": item["reason"]})
                         for key in DATASETS[dataset]}
            else:
                raise ValueError(f"Unknown run status: {status}")
            for key, (score, diag) in pairs.items():
                scores[key], diagnostics[key] = score, diag
        methods.append(dict(key=method, short=short, label=SOFTWARE_NAMES[short],
                            color=method_color(short), marker="o",
                            evidence="matched-run scoring ledger", scores=scores, diagnostics=diagnostics))
    return methods, {**manifest, "sources": sources}


def write_score_tables(output, methods, endpoints):
    with (output / "review_endpoint_scores.tsv").open("x", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(("Configuration", "Endpoint", "Value", "Semantics", "Availability"))
        for method in methods:
            for key, label in endpoints.items():
                score = method["scores"][key]
                diag = method["diagnostics"][key]
                writer.writerow((SOFTWARE_NAMES[method["short"]], label, "NA" if score is None else score,
                                 diag["semantics"], diag.get("reason", "validated")))

    with (output / "benchmark_precision_recall_f1.tsv").open("x", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(("Benchmark", "Configuration", "F1", "Precision", "Recall"))
        for key, name in TABLES.items():
            def rank(method):
                value = method["scores"][key]
                return -value if value is not None else float("inf")
            for method in sorted(methods, key=rank):
                score = method["scores"][key]
                diag = method["diagnostics"][key]
                values = ["NA"] * 3 if score is None else [score, diag["precision"], diag["recall"]]
                writer.writerow((name, SOFTWARE_NAMES[method["short"]], *values))
