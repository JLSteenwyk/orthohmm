"""Validated source tables for the Iris supplement. No raw-run dependency."""

import csv
from hashlib import sha256
from itertools import product
import json
from pathlib import Path

import numpy as np

from build_iris_figures import ROOT, checked_panel


HERE = Path(__file__).resolve().parent
RESULTS = ROOT / "benchmark_tools/results"
INPUTS = {
    HERE / "qfo_pair_coverage.json": "b40950e55d3b6f540540485f71465f79c2426f45d2e8ea272d05cc068ec38201",
    HERE / "generation_repeats.tsv": "96d468933138520bb3845dc3adeaed2bf775e3ab6d67fad473f697e8e2bcba8d",
    RESULTS
    / "orthobench_paired_uncertainty_20260916.json": "660ead29c5b6ac0b8278cd1e62cdcdb0a513db81dda317e634b805e661d70ba9",
    RESULTS
    / "orthobench_factorial_results_20260916.json": "6a0d588b5cb47c60fc6bc8bae8aa0c83e5f2aadb11de970919d8c6527c387141",
    RESULTS
    / "qfo_corrected_factorial_complete_20260919/swiss_bootstrap.json": "f777dead1294b3810c0479877aade7fb4411c0544696f671226ff198432e9211",
}
TIMING = {"original": "OrthoHMM1", "sensitive": "OrthoHMM2-Seq", "phylogeny": "OrthoHMM2-Phy"}
COMPARISONS = {
    "OrthoBench": "OB",
    "VGNC": "VGNC",
    "SwissTrees": "SwissTrees",
    "TreeFam-A": "TreeFam",
    "Three Kingdoms": "TK",
}
FACTORS = ["Profile refinement", "Candidate expansion", "Reconciliation"]


def repeats():
    with (HERE / "generation_repeats.tsv").open() as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))
    if sorted((r["method"], int(r["repeat"])) for r in rows) != sorted(product(TIMING, (1, 2, 3))):
        raise ValueError("Timing panel must have three repeats of each method")
    for r in rows:
        if r["status"] != "validated" or not 0 < float(r["search_s"]) <= float(r["elapsed_s"]):
            raise ValueError("Invalid timing record")
    return [
        dict(
            method=TIMING[r["method"]],
            repeat=int(r["repeat"]),
            elapsed=float(r["elapsed_s"]),
            search=float(r["search_s"]),
        )
        for r in rows
    ]


def ratios(counts):
    tp, fp, fn = counts.T
    return 100 * np.column_stack((2 * tp / (2 * tp + fp + fn), tp / (tp + fp), tp / (tp + fn)))


def paired(report, methods):
    names = sorted(report["families"])
    if len(set(names)) != 70 or len(names) != 70:
        raise ValueError("Expected 70 distinct reference groups")
    # One shared vector of family frequencies per replicate. Recompute the global
    # weighted ratios, not the mean of per-family F1 or a bootstrap of pairs.
    draws = np.random.default_rng(report["seed"]).multinomial(
        70, np.full(70, 1 / 70), size=report["replicates"]
    )
    raw = []
    measures = []
    for label in ["OrthoHMM2-Phy", "OrthoFinder-Phy"]:
        method = methods[label]
        rows = {r["refog"]: r for r in report["scores"][method["key"]]["refog_records"]}
        if sorted(rows) != names:
            raise ValueError("Mismatch between reference IDs")
        counts = np.array(
            [[rows[k][v] for v in ("true_positive", "false_positive", "false_negative")] for k in names]
        )
        genes = np.array([rows[k]["genes"] for k in names])
        np.testing.assert_array_equal(counts[:, 0] + counts[:, 2], genes * (genes - 1) / 2)
        if raw:
            np.testing.assert_array_equal(raw[0][0], genes)
        raw.append((genes, counts))
        weighted = counts / (genes[:, None] - 1)
        totals = weighted.sum(axis=0)
        points = ratios(totals)[0]
        np.testing.assert_allclose(points[0], 100 * method["scores"]["OB"], atol=1e-9, rtol=0)
        measures.append(
            (points, ratios(draws @ weighted), ratios(counts)[:, 0], ratios(totals - weighted)[:, 0])
        )
    reference = report["comparisons"][methods["OrthoHMM2-Phy"]["key"]]
    point, samples, individual, omitted = [a - b for a, b in zip(*measures)]
    intervals = []
    for j, (title, key) in enumerate(
        zip(["F1", "Precision", "Recall"], ["f_score", "precision", "recall"])
    ):
        row = reference["metrics"][key]
        lower, upper = np.quantile(samples[:, j], [0.025, 0.975])
        np.testing.assert_allclose(
            [point[j], lower, upper],
            [row["difference_percentage_points"], *row["paired_percentile_ci"]],
            atol=1e-9,
            rtol=0,
        )
        intervals.append(dict(metric=title, delta=point[j], lower=lower, upper=upper))
    families = []
    for i, name in enumerate(names):
        families.append(
            dict(
                family=Path(name).stem,
                genes=int(raw[0][0][i]),
                hmm_f1=measures[0][2][i] / 100,
                finder_f1=measures[1][2][i] / 100,
                hmm_extra=int(raw[0][1][i, 1]),
                finder_extra=int(raw[1][1][i, 1]),
                delta=individual[i],
                without=omitted[i],
            )
        )
    return intervals, families


def mode_comparison(methods):
    rows = []
    for name, key in COMPARISONS.items():
        for tool in ("OrthoHMM2", "OrthoFinder"):
            a, b = [methods[tool + "-" + suffix]["scores"][key] for suffix in ("Seq", "Phy")]
            rows.append(dict(benchmark=name, tool=tool, sequence=a, phylogeny=b, delta=100 * (b - a)))
    return rows


def factorial(ob, sw, methods):
    if ob["failed_cells"] or (ob["multiplicity_endpoints"], sw["multiplicity_endpoints"]) != (36, 42):
        raise ValueError("Wrong factorial or multiplicity plan")
    cells = []
    for p, c, r in product((0, 1), repeat=3):
        key = f"p{p}_c{c}_r{r}"
        cells.append(
            dict(
                cell=key,
                profile=p,
                expansion=c,
                reconciliation=r,
                OB=ob["point_estimates_percent"][key]["f_score"] / 100,
                SwissTrees=sw["point_estimates"][key]["F1"],
            )
        )
    scores = {v["cell"]: v for v in cells}
    for key, label in [("p1_c0_r0", "OrthoHMM2-Seq"), ("p1_c1_r1", "OrthoHMM2-Phy")]:
        for endpoint in ("OB", "SwissTrees"):
            # SwissTrees counts carry more digits than the official displayed precision/recall.
            np.testing.assert_allclose(
                scores[key][endpoint], methods[label]["scores"][endpoint], atol=1e-7, rtol=0
            )
    ob_effects = {(v["off"], v["on"]): v["metrics"]["f_score"] for v in ob["comparisons"]}
    sw_effects = {
        (v["reference"], v["candidate"]): v["metrics"]["F1"]
        for v in sw["comparisons"]
        if v["kind"] == "simple_effect"
    }
    if len(ob_effects) != 12 or ob_effects.keys() != sw_effects.keys():
        raise ValueError("Different simple contrasts")
    effects = []
    for i, factor in enumerate(FACTORS):
        for fixed in product((0, 1), repeat=2):

            def cell(bit):
                a = list(fixed)
                a.insert(i, bit)
                return "p{}_c{}_r{}".format(*a)

            off, on = cell(0), cell(1)
            result = dict(factor=factor, off=off, on=on)
            for endpoint, source, scale, field in [
                ("OB", ob_effects, 1, "difference_percentage_points"),
                ("SwissTrees", sw_effects, 100, "difference"),
            ]:
                x = source[off, on]
                delta = x[field] * scale
                np.testing.assert_allclose(
                    delta, 100 * (scores[on][endpoint] - scores[off][endpoint]), atol=1e-9, rtol=0
                )
                low, high = x["bonferroni_percentile_ci"]
                result.update(
                    {
                        endpoint + "_delta": delta,
                        endpoint + "_lower": scale * low,
                        endpoint + "_upper": scale * high,
                    }
                )
            effects.append(result)
    return cells, effects


def coverage(report, methods):
    sizes = np.asarray(report["sizes"])
    order = report["species_order"]
    if (
        sorted(report["inputs"]) != order
        or len(order) != 78
        or len(sizes) != 78
        or min(sizes) <= 0
        or sum(sizes) != 984137
        or set(report["methods"]) != {m["key"] for m in methods.values()}
    ):
        raise ValueError("Changed corrected QfO input panel")
    pooled = []
    proteomes = []
    for label, m in methods.items():
        record = report["methods"][m["key"]]
        n = record["proteins"]
        counts = np.asarray(record["by_proteome"])
        if (
            counts.shape != sizes.shape
            or sum(counts) != n
            or (counts < 0).any()
            or (counts > sizes).any()
            or float(m["diagnostics"]["FAS"]["assessed_relations"]) != record["pairs"]
        ):
            raise ValueError("Different QfO population")
        pooled.append(
            dict(
                method=label,
                proteins=n,
                coverage=100 * n / 984137,
                pairs=record["pairs"],
                **{k: m["scores"][k] for k in ("EC", "GO", "FAS")},
            )
        )
        for key, total, num in zip(order, sizes, counts, strict=True):
            proteomes.append(
                dict(
                    method=label,
                    proteome=key,
                    total=int(total),
                    covered=int(num),
                    coverage=100 * num / total,
                )
            )
    return sorted(pooled, key=lambda r: -r["coverage"]), proteomes


def load():
    for path, digest in INPUTS.items():
        if sha256(path.read_bytes()).hexdigest() != digest:
            raise ValueError("Changed supplementary input: " + path.name)
    methods = {m["label"]: m for m in checked_panel()}
    reports = {p.name: json.loads(p.read_text()) for p in INPUTS if p.suffix == ".json"}
    intervals, families = paired(reports["orthobench_paired_uncertainty_20260916.json"], methods)
    cells, effects = factorial(
        reports["orthobench_factorial_results_20260916.json"], reports["swiss_bootstrap.json"], methods
    )
    pooled, proteomes = coverage(reports["qfo_pair_coverage.json"], methods)
    return methods, dict(
        repeats=repeats(),
        intervals=intervals,
        families=families,
        modes=mode_comparison(methods),
        cells=cells,
        effects=effects,
        coverage=pooled,
        proteomes=proteomes,
    )
