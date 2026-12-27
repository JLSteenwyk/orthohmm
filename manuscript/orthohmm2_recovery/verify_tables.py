"""Inspect the workbook as a reader, the TSV archive and cross-table invariants."""
from collections import Counter
from csv import DictReader
from hashlib import sha256
from io import StringIO
import json
from math import isclose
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


def invariants(p):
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
    check(sum(int(r["complete"]) for r in p["S12a"]) == 1600, "representation cases")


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
