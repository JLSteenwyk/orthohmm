"""Inspect the workbook as a reader, the TSV archive and cross-table invariants."""
from collections import Counter
from csv import DictReader
from hashlib import sha256
from io import StringIO
import json
from math import isclose, prod
from pathlib import Path
from statistics import mean
import sys
from zipfile import ZipFile

import openpyxl

NAME = "Supplementary_Tables"
ENDPOINTS = ("OrthoBench", "VGNC", "SwissTrees", "TreeFam-A", "Three Kingdoms")
METRICS = ("precision", "recall", "f1")


def check(ok, detail):
    if not ok:
        raise ValueError(detail)


def near(a, b):
    check(isclose(float(a), float(b), abs_tol=1e-10, rel_tol=1e-12), (a, b))


def records(file):
    return list(DictReader(StringIO(file.decode("utf-8")), delimiter="\t"))


def products(out):
    wb = openpyxl.load_workbook(out / (NAME + ".xlsx"))
    guide = wb["Guide"]
    total = 0
    with ZipFile(out / (NAME + ".zip")) as z:
        check(z.testzip() is None, "bad ZIP")
        manifest = dict(line.split("  ")[::-1] for line in z.read("SHA256SUMS").decode().splitlines())
        check(len(z.namelist()) == len(manifest) + 1, "archive manifest")
        for entry, digest in manifest.items():
            check(sha256(z.read(entry)).hexdigest() == digest, entry)
        catalog = records(z.read("Guide.tsv"))
        found = [p["table"] for p in catalog]
        check(wb.sheetnames == ["Guide", *found], "worksheet order")
        check({k for k in manifest if k.startswith("Table_")} ==
              {"Table_" + k + ".tsv" for k in found}, "unlisted data")
        lookup = {r[0].value: r for r in guide if r[0].hyperlink}
        check(list(lookup) == found, "missing sheet link")
        result = {}
        for p in catalog:
            key = p["table"]
            sheet = wb[key]
            check(lookup[key][0].hyperlink.location == key + "!A1", key)
            check(sheet["A1"].hyperlink.location == "Guide!A1", key)
            check(sheet["B1"].value.endswith(p["title"]) and p["interpretation"] == sheet["A2"].value, key)
            data = records(z.read("Table_" + key + ".tsv"))
            check(len(data) == int(p["rows"]) == sheet.max_row - 3, key)
            check([s.value for s in sheet[3]] == [h.replace("_", " ") for h in data[0]], key)
            for cells, row in zip(sheet.iter_rows(min_row=4), data, strict=True):
                for v, expected in zip(cells, row.values(), strict=True):
                    check(v.data_type not in {"f", "e"}, (key, v.coordinate))
                    if v.data_type == "n":
                        check(isclose(v.value, float(expected), abs_tol=0, rel_tol=1e-15), (key, v.coordinate))
                    else:
                        check(v.value == expected, (key, v.coordinate, v.value, expected))
                    total += 1
            result[key] = data
    wb.close()
    return result, total


def official(p):
    # The score table is an independent read; compare at manuscript precision and re-rank.
    rates = {(r["arm"], r["configuration"], r["endpoint"]): r for r in p["S5a"]}
    check(len(rates) == 64, "independent scores")
    for panel in ("control", "recovery"):
        methods = [r for r in p["S4a"] if r["panel"] == panel]
        check(len(methods) == 10, panel)
        for r in methods:
            name = r["configuration"]
            source = panel if name.startswith("OrthoHMM2") else "external"
            vals, ranks = [], []
            for ep in ENDPOINTS:
                row = rates[source, name, ep]
                f = float(row["f1"])
                near(f, 2 / (1 / float(row["precision"]) + 1 / float(row["recall"])))
                near(r[ep + "_F1"], f)
                scores = [float(s[ep + "_F1"]) for s in methods]
                x = float(r[ep + "_F1"])
                rank = 1 + sum(v > x for v in scores) + .5 * (scores.count(x) - 1)
                near(r[ep + "_rank"], rank)
                vals.append(f)
                ranks.append(rank)
            near(r["mean_rank"], mean(ranks))
            near(r["mean_F1"], mean(vals))
            near(r["primary_mean_F1"], mean(vals[:3]))
            near(r["dataset_balanced_F1"], (vals[0] + mean(vals[1:4]) + vals[4]) / 3)
    for r in p["S6a"]:
        group = r["setting"] in ("OrthoBench","Three Kingdoms") or r["study"] == "YGOB"
        check(r["product"] == ("membership" if group or r["mode"] == "seq" else "native"),
              ("Wrong comparison product",r["study"],r["mode"]))
        if r["study"] != "principal":
            continue
        name = "OrthoHMM2-" + r["mode"].title()
        for arm in ("control", "recovery"):
            row = rates[arm, name, r["setting"]]
            for m in METRICS:
                near(row[m], r[m + "_" + arm])
            for axis in ("tp", "fp"):
                suffix = ("lost_tp" if axis == "tp" else "removed_fp") if arm == "control" else "added_" + axis
                near(row[axis], int(r["retained_" + axis]) + int(r[suffix]))


def family_omissions(p):
    prior = {(r["configuration"], r["other"], r["metric"]): r for r in p["S4b"]}
    guards = {(r["configuration"], int(r["at_most"]), r["endpoint"]): r for r in p["S4d"]}
    check(len(prior) == 72 and len(guards) == 24, "family omission design")
    counts = {1: (71, 1, 19, 1, 256), 2: (2486, 1, 172, 1, 32641)}
    fields = ["total", "precision_ok", "recall_ok", "f1_ok", "p_f1_ok", "p_r_f1_ok"]
    for name in ("OrthoHMM2-Seq", "OrthoHMM2-Phy"):
        for lim, ns in counts.items():
            parts = [guards[name, lim, e] for e in ENDPOINTS]
            check([int(r["total"]) for r in parts] == list(ns), "subset counts")
            for r in parts:
                n, a, b, c, ac, abc = [int(r[k]) for k in fields]
                check(max(0, a+c-n) <= ac <= min(a, c) <= max(a, c) <= n and
                      max(0, ac+b-n) <= abc <= min(ac, b) <= n, "protection counts")
            for k in fields:
                check(prod(int(r[k]) for r in parts) == int(guards[name, lim, "joint"][k]), k)
    grid = {}
    for r in p["S4c"]:
        key = r["configuration"], r["other"], r["metric"]
        lim = int(r["at_most"])
        near(r["observed"], prior[key]["delta"])
        lo, hi = (float(r[k]) for k in ("minimum", "maximum"))
        check(lo <= float(r["observed"]) <= hi, "omissions exclude observed")
        grid[key, lim] = lo, hi
        better, same, worse = (int(r[k]) for k in ("better", "tied", "worse"))
        check(min(better, same, worse) >= 0 and better + same + worse ==
              int(r["total"]) == prod(counts[lim]), "omission sum")
        if r["metric"] == "mean_rank":
            better, worse = worse, better
        check((lo < 0) == (worse > 0) and (hi > 0) == (better > 0), "omission sign")
    check(len(grid) == 144, "omission contrasts")
    for key in prior:
        a, b = grid[key, 1]
        c, d = grid[key, 2]
        check(c <= a <= b <= d, "nested contrasts")


def error_margins(p):
    observed = {(r["mode"], r["setting"]):r for r in p["S6a"] if r["study"]=="principal"}
    rows = {(r["mode"], r["endpoint"], r["axis"], r["order"]):r for r in p["S6f"]}
    check(len(rows)==40, "margin inventory")
    for (mode,ep), source in observed.items():
        n = int(source["added_tp"])
        for axis in ("precision","recall"):
            bad, good = (rows[mode,ep,axis,key] for key in ("most","least"))
            check(int(bad["last_safe_n"]) <= int(good["last_safe_n"]) and
                  float(bad["one"]) <= float(good["one"]), "error order")
            for row in (bad, good):
                near(row["control"],source[axis+"_control"])
                near(row["recovery"],source[axis+"_recovery"])
                check(n==int(row["added_tp"]) and float(row["last_rate"])>=float(row["control"]),
                      "recovery margin")
                last = int(row["last_safe_n"])
                check(0<=last<=n and (last>0)==(float(row["one"])>=float(row["control"])), "first substitution")
                if last==n:
                    check({row[k] for k in ("first_loss_n","first_rate","first_f1")}=={"NA"}, "no crossing")
                else:
                    check(int(row["first_loss_n"])==last+1 and float(row["first_rate"])<float(row["control"]),
                          "first strict loss")


def invariants(p):
    error_margins(p)
    family_omissions(p)
    check(len({r["job"] for r in p["S1"]}) == 72, "S1 job repetition")
    for r in p["S1"]:
        check((r["window"] == "earlier") == (r["block"] in {"1", "2", "3"}), "S1 window")
        check(int(r["task_memory_peak_bytes"]) > 0, "S1 memory")
    check([int(r["changed"]) for r in p["S3"]] == [0, 23, 34], "S3 representation")
    for r in p["S8a"]:
        for lhs, a, b in (("before", "retained", "lost"), ("supported", "retained", "gained"),
                          ("references", "supported", "missing")):
            near(r[lhs], int(r[a]) + int(r[b]))
    for r in p["S9b"]:
        near(r["joint"], sum(float(r[s]) for s in ("root_filter", "family", "guide", "satellite")))
    for k in ("seq", "phy"):
        for ep in (*ENDPOINTS, "five-way"):
            for m in METRICS:
                selected = [r for r in p["S9d"] if (r["mode"], r["endpoint"], r["measure"]) == (k, ep, m)]
                check(len(selected) == 4, (k, ep, m))
                near(sum(float(r["average"]) for r in selected), selected[0]["change"])
    cells = Counter((r["phase"], r["seed"], r["condition"], r["mode"]) for r in p["S10a"])
    check(len(cells) == 160 and set(cells.values()) == {3}, "simulation cells")
    for r in p["S10a"]:
        tp, fp, fn = (int(r[k]) for k in ("tp", "fp", "fn"))
        near(r["predicted_pairs"], tp + fp)
        near(r["f1"], 2 * tp / (2 * tp + fp + fn))
    for row in p["S9e"]:
        n = int(row["taxa"])
        check(int(row["total_taxon_pairs"]) == n*(n-1)//2, "coverage denominator")
        check(int(row["shared_exact_markers"]) <= int(row["markers"]), "markers")
    for row in p["S9f"]:
        check(int(row["symmetric_difference"]) ==
              2*(int(row["per_tree"])-int(row["shared"])), "disagreement")
    for row in p["S9g"]:
        if int(row["positives"]):
            near(float(row["delta_tp"])/int(row["positives"]), row["raw_d_recall"])
        check(abs(int(row["gain"])) <= int(row["turnover"]), "signed gain")
    matched_graph(p)
    development(p)
    check(sum(int(r["complete"]) for r in p["S12a"]) == 1600, "representation cases")


def development(p):
    def active(r, tag):
        return (r["mode"], r["reference"], r["keep_f1"], r["outcome"]) == tag

    for r in p["S13a"]:
        tag = (r["mode"], r["reference"], r["keep_f1"], r["outcome"])
        values = [v for v in p["S13b"] if active(v, tag)]
        steps = [(float(v["cost"]),float(v["score"])) for v in values]
        check(steps[0][0]==0 and all(a<c and b<d for (a,b),(c,d) in zip(steps,steps[1:])), tag)
        x,y = steps[0 if r["cost_limit"]=="zero" else -1]
        near(r["best"],y)
        near(r["lowest_cost_at_best"],x)
        for t in values:
            ties = [v for v in p["S13c"] if active(v, tag) and v["cost"] == t["cost"]]
            check(len(ties)==int(t["tied"]),tag)
            for v in ties:
                for col,m in zip(("mean_P","mean_R","mean_F1"),METRICS):
                    near(v[col],mean(float(v[e+"_"+m]) for e in ENDPOINTS))
                near(v[t["outcome"]], t["score"])


def matched_graph(p):
    calibration = [r for r in p["S10c"] if r["split"] == "calibration"]
    selected = min(calibration, key=lambda r: (abs(float(r["difference"])), float(r["cutoff"])))
    (report,) = [r for r in p["S10c"] if r["split"] == "reporting"]
    check(len(calibration) == 15 and selected["chosen"] == report["chosen"] == "1"
          and float(selected["cutoff"]) == float(report["cutoff"]) == 1e-40, "cutoff")
    for r in p["S10c"]:
        near(r["difference"], float(r["diamond_recall"]) - float(r["hmm_recall"]))
    cases = p["S10d"]
    groups = Counter((r["condition"], r["arm"]) for r in cases)
    check(len(groups) == 14 and set(groups.values()) == {5}, "reporting groups")
    for arm in ("hmm", "diamond"):
        near(mean(float(r["homology_recall"]) for r in cases if r["arm"] == arm), report[arm + "_recall"])

    def rate(r, metric):
        if metric == "homology_recall":
            return float(r[metric])
        t, f, n = (int(r[k]) for k in ("tp", "fp", "fn"))
        check(t + n == int(r["positives"]), "orthology denominator")
        return dict(precision=t/(t+f), recall=t/(t+n), f1=2*t/(2*t+f+n))[metric]

    for r in p["S10e"]:
        c, metric = r["condition"], r["metric"]
        active = [v for v in cases if c in ("overall", v["condition"])]
        for arm in ("hmm", "diamond"):
            near(mean(rate(v, metric) for v in active if v["arm"] == arm), r[arm])
        near(float(r["hmm"]) - float(r["diamond"]), r["delta"])
        near(mean(float(v) for k, v in r.items() if k.startswith("delta_")), r["delta"])
        if metric == "homology_recall":
            continue
        for axis, n in (("direct", 4), ("path", 5), ("other_path", 2)):
            rows = [v for v in p["S10f"] if v["condition"] == c and v["axis"] == axis]
            check(len(rows) == n, (c, axis))
            near(sum(float(v[metric + "_delta"]) for v in rows), r["delta"])
            for arm in ("hmm", "diamond"):
                for k in ("tp", "fp"):
                    check(sum(int(v[arm+"_"+k]) for v in rows) ==
                          sum(int(v[k]) - int(v["common_"+k]) for v in active if v["arm"] == arm),
                          (axis, arm, k))


def main(out):
    tables, total = products(out)
    official(tables)
    invariants(tables)
    result = dict(worksheets=len(tables), rows=sum(map(len, tables.values())), cells=total,
                  sha256={suffix: sha256((out / (NAME + suffix)).read_bytes()).hexdigest()
                          for suffix in (".xlsx", ".zip")})
    (out / "evidence").mkdir(exist_ok=True)
    (out / "evidence/tables.json").write_text(json.dumps(result, indent=2) + "\n")
    print(result)


if __name__ == "__main__":
    main(Path(sys.argv[1]))
