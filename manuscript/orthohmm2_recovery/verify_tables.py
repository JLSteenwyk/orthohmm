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


def joint_changes(p):
    def counts(*keys):
        return (int(summary[k]) for k in keys)

    def intersection(together, *parts):
        check(max(0, sum(parts)-(len(parts)-1)*n) <= together <= min(parts) <= max(parts) <= n,
              ("paired intersection", together, parts))

    priors = {(r["configuration"],r["metric"]):r for r in p["S4b"] if r["other"]=="control"}
    panels = {r["configuration"]:r for r in p["S4e"]}
    modes = ["OrthoHMM2-Seq", "OrthoHMM2-Phy"]
    check(set(panels) == {*modes,"both"}, "paired configurations")
    changes = {(r["configuration"],r["endpoint"],r["metric"]):r for r in p["S4f"]}
    controls = {(r["mode"],r["setting"]):r for r in p["S6a"] if r["study"]=="principal"}
    check(len(changes)==30, "paired rates")
    n = 20000
    for name,summary in panels.items():
        check(int(summary["draws"])==n, "paired sample size")
        a,b,c = counts(*METRICS)
        intersection(int(summary["precision_f1"]), a, c)
        intersection(int(summary["all_rates"]), a, b, c)
        intersection(int(summary["mean_and_rank"]), *counts("higher_mean","better_rank"))
        intersection(int(summary["requirements"]),
                     *counts("busco","substantial","precision_f1","mean_and_rank"))
        intersection(int(summary["requirements_and_recall"]), b, int(summary["requirements"]))
        if name=="both":
            for key in summary.keys()-{"configuration","draws"}:
                intersection(int(summary[key]), *(int(panels[mode][key]) for mode in modes))
            continue
        for k,v in (("higher_mean","mean_F1"), ("better_rank","mean_rank")):
            near(int(summary[k])/n, priors[name,v]["better"])
        for k in METRICS:
            preserved = []
            for e in ENDPOINTS:
                row = changes[name,e,k]
                near(row["point"], controls[name[-3:].lower(),e][k+"_delta"])
                low,tied,high = (int(row[t]) for t in ("lower","equal","higher"))
                check(min(low,tied,high)>=0 and low+tied+high==int(row["draws"])==n, "paired totals")
                preserved.append(tied+high)
                fixed = e in ("VGNC","TreeFam-A")
                check(int(row["fixed"])==int(fixed), "pooled endpoint")
                qs = [row[x] for x in ("low","median","high")]
                if fixed:
                    x = float(row["point"])
                    check(set(qs)=={"NA"} and [low,tied,high]==[n*(x<0),n*(x==0),n*(x>0)], "fixed changes")
                else:
                    y,z,t = map(float,qs)
                    check(-1<=y<=z<=t<=1, "paired interval")
            intersection(int(summary[k]), *preserved)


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


def input_files(p):
    downloads = {(r["study"],r["name"]):r for r in p["S2e"]}
    files = p["S2d"]
    check(len(downloads)==28 and len(files)==118, "source inventory")
    check(Counter(r["study"] for r in files)=={"qfo":78,"ob":12,"three":12,"ygob":16},
          "protein files per dataset")
    for r in files:
        download = downloads[r["study"],r["source"]]
        check(download["status"]==r["status"] and all(len(t["sha256"])==64 for t in (r,download)),
              "source receipt")
        check(int(r["ob4"])<=int(r["ob8"])<=int(r["study"]=="ob"),"nested subsets")
    for r in p["S2b"]:
        key = r["dataset"]
        selected = [t for t in files if t["study"]==key or t.get(key)=="1"]
        members = {s["filename"]:s["sha256"] for s in selected}
        check(len(members)==len(selected) and sha256(json.dumps(members,sort_keys=True).encode()).hexdigest()
              ==r["input_sha"] and sum(int(s["proteins"]) for s in selected)==int(r["genes"]),
              ("input manifest", key))
    historical, = [r for r in files if r["status"]=="historical_copy_required"]
    today, = p["S2f"]
    dl = downloads["three",historical["source"]]
    check(today["url"]==dl["url"] and today["compressed"]!=dl["sha256"]
          and historical["filename"]==today["filename"]=="Xeno.fasta"
          and today["fasta"]!=historical["sha256"] and today["proteins"]!=historical["proteins"],
          "historical vs newer input")


def invariants(p):
    input_files(p)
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
    paired_origins(p)
    matched_graph(p)
    development(p)
    perturbations(p)
    check(sum(int(r["complete"]) for r in p["S12a"]) == 1600, "representation cases")


def yeast(p):
    exact = {r["panel"]:r for r in p["S5d"]}
    u = exact.pop("union")
    for key in ("targets", "matching_targets"):
        check(int(u[key]) == sum(int(r[key]) for r in exact.values()), "exact targets")
    for r in [u, *exact.values()]:
        check(int(r["queries"]) == int(r["labeled"]) + int(r["unlabeled"]), "exact labels")
        check(int(r["pillars"]) <= int(r["labeled"]), "exact families")
    for r in p["S5e"]:
        old, new, common, plus, minus, neither = (int(r[k]) for k in "before after both gained lost neither".split())
        check(old == common + minus and new == common + plus and
              int(r["total"]) == old + plus + neither, "similarity partition")
    n, = [int(r["after"]) for r in p["S5e"] if r["unit"] == "pillar"]
    for key, name, count in (("gene","queries",("labeled","unlabeled")), ("pillar","pillars",("pillars",))):
        rows = [r for r in p["S5i"] if r["unit"] == key]
        check(len({(r["exact"],r["historical"],r["corrected"]) for r in rows})==len(rows)==8, key)
        def amount(flag):
            return sum(int(r[k]) for r in rows if r[flag]=="1" for k in count)
        s, = [r for r in p["S5e"] if r["unit"] == key]
        near(amount("exact"),u[name])
        near(amount("historical"),s["before"])
        near(amount("corrected"),s["after"])
    rates = {(r["scope"], r["mode"], r["arm"]): r for r in p["S5f"]}
    check(len(rates) == 30, "scores by mask")
    for (s, mode, arm), r in rates.items():
        t, f, m = [float(r[k]) for k in ("tp", "fp", "fn")]
        near(t + m, r["positive_pairs"])
        for k,v in zip(METRICS, (t/(t+f), t/(t+m), 2*t/(2*t+f+m))):
            near(r[k], v)
        if s != "full":
            continue
        if arm == "orthofinder":
            key = {"seq":"sequence_only", "phy":"full"}[mode]
            old, = [a for a in p["S5c"] if a["arm"] == "orthofinder_"+key]
        else:
            old, = [a for a in p["S5a"] if (a["endpoint"],a["arm"],a["configuration"])
                    == ("YGOB",arm,"OrthoHMM2-"+mode.capitalize())]
        for k in ("tp","fp","fn",*METRICS):
            near(r[k], old[k])
        parts = [rates["screen_"+z,mode,arm] for z in ("positive","negative")]
        near(n, parts[0]["pillars"])
        for k in ("tp","fp","fn","genes","pillars","positive_pairs","singletons"):
            near(sum(float(a[k]) for a in parts),r[k])
        for k,mask,field in (("genes","drop_gene","labeled"),("pillars","drop_pillar","pillars")):
            near(int(r[k])-int(rates[mask,mode,arm][k]), u[field])
    for r in p["S5g"]:
        a,b = [rates[r["scope"],r["mode"],k] for k in ("control","recovery")]
        t,f,x,y,l,g,o = (float(r[k]) for k in
                         "retained_tp retained_fp added_tp added_fp lost_tp removed_fp neither".split())
        for v,k in zip((t+l,f+g,o+x,t+x,f+y,o+l), [a[c] for c in ("tp","fp","fn")]+
                                                  [b[c] for c in ("tp","fp","fn")]):
            near(v,k)
        if x+y:
            near(x/(x+y), r["marginal_precision"])
        else:
            check(r["marginal_precision"]=="NA", "undefined precision")
    for r in p["S5h"]:
        a,b = [rates[r["scope"],r["mode"],k] for k in (r["reference"],"recovery")]
        near(r["earlier"],a[r["metric"]])
        near(r["recovery"],b[r["metric"]])
        near(r["delta"],float(r["recovery"])-float(r["earlier"]))
        near(r["pillars"],a["pillars"])
        check(int(r["replicates"]) == 20000 and -1<=float(r["low"])<=float(r["high"])<=1, "paired draws")


def yeast_mix(p):
    def matches(key,**kw):
        return [r for r in p[key] if all(r[k]==v for k,v in kw.items())]
    def one(key,**kw):
        x, = matches(key,**kw)
        return x

    for effect in p["S5m"]:
        which = {k:effect[k] for k in ("scope","mode")}
        changes = one("S5g",**which)
        pieces = matches("S5j",**which)
        check(len({(r["first"],r["second"]) for r in pieces})==len(pieces)==10, "pair types")
        for move,hit,miss in (("added","added_tp","added_fp"),("removed","lost_tp","removed_fp"),
                              ("retained","retained_tp","retained_fp")):
            totals = one("S5k",move=move,**which)
            for k,field in (("tp",hit),("fp",miss)):
                near(totals[k],sum(int(r[field]) for r in pieces))
                near(totals[k],changes[field])
            for text,fields in (("negative",("two_positive","crossing","two_negative")),
                                ("_one",("no_singleton","one_singleton","two_singletons"))):
                histogram = Counter()
                for r in pieces:
                    n = sum(text in r[side] for side in ("first","second"))
                    histogram[n] += int(r[miss])
                for n,field in enumerate(fields):
                    near(totals[field],histogram[n])
                near(totals["touching_"+("negative" if text=="negative" else "singleton")],
                     histogram[1]+histogram[2])
        parts = matches("S5l",**which)
        check({r["screen"] for r in parts}=={"negative","positive"} and len(parts)==2,"strata")
        for arm in ("control","recovery"):
            fraction = sum(float(r[arm+"_share"])*float(r[arm+"_precision"]) for r in parts)
            near(sum(float(r[arm+"_share"]) for r in parts),1)
            near(fraction,effect[arm])
            near(fraction,one("S5f",**which,arm=arm)["precision"])
        for row in parts:
            w,x,p0,p1 = (float(row[k]) for k in
                         ("control_share","recovery_share","control_precision","recovery_precision"))
            near(row["within"],(w+x)*(p1-p0)/2)
            near(row["composition"],(p0+p1)*(x-w)/2)
        for k in ("within","composition"):
            near(effect[k],sum(float(a[k]) for a in parts))
        near(effect["delta"],float(effect["recovery"])-float(effect["control"]))
        near(effect["delta"],float(effect["within"])+float(effect["composition"]))


def paired_origins(p):
    expected = {"single_copy", "speciation", "conflict", "hmm_complement", "hmm_island"}
    key = ("dataset", "condition", "endpoint", "arm")
    inventory = {tuple(row[k] for k in key): row for row in p["S9h"]}
    check(len(inventory) == 24, "pair origin inventory")
    for cell, summary in inventory.items():
        subset = [r for r in p["S9i"] if tuple(r[k] for k in key) == cell]
        parts = {r["route"]: r for r in subset}
        check(len(subset) == 5 and set(parts) == expected, "route coverage")
        for entry in subset:
            near(entry["predicted"], sum(int(entry[k]) for k in ("tp", "fp", "unlabelled")))
            check(entry["cases"] == summary["cases"], "wrong case count")
        numbers = {k: int(v["predicted"]) for k,v in parts.items()}
        total = sum(numbers.values())
        high = numbers["speciation"] + numbers["single_copy"]
        trees = numbers["speciation"] + numbers["conflict"]
        added = numbers["hmm_complement"] + numbers["hmm_island"]
        for name, val in [("predicted", total), ("high", high), ("tree", trees), ("joined", added),
                          ("single_copy", numbers["single_copy"]), ("without_tree", total-trees),
                          ("frac_high_no_tree", numbers["single_copy"]/high),
                          ("frac_without_tree", (total-trees)/total)]:
            near(summary[name], val)
        phase, condition, endpoint, arm = cell
        if phase == "qfo":
            data = [r for r in p["S5a"] if (r["configuration"], r["arm"], r["endpoint"])
                    == ("OrthoHMM2-Phy", arm, endpoint)]
            near(data[0]["pairs"], total)
            if arm == "recovery":
                for name in ("hmm_island", "hmm_complement"):
                    support = [r for r in p["S8c"] if r["endpoint"] == endpoint and r["source"] == name]
                    for k in ("tp", "fp", "unlabelled"):
                        near(parts[name][k], sum(int(r[k]) for r in support))
        else:
            label = "original" if arm == "control" else arm
            data = [r for r in p["S10a"] if (r["phase"], r["condition"], r["mode"], r["arm"])
                    == (phase, condition, "phy", label)]
            near(sum(int(r["predicted_pairs"]) for r in data), total)
        near(len(data), summary["cases"])
        for k in ("tp", "fp"):
            near(sum(int(r[k]) for r in data), sum(int(r[k]) for r in subset))
        if arm == "control":
            check(added == 0, "control joins")
            near(inventory[phase,condition,endpoint,"recovery"]["single_copy"], numbers["single_copy"])


def perturbations(p):
    def grid(rows, keys):
        index = {tuple(r[k] for k in keys.split()): r for r in rows}
        check(len(index)==len(rows),"duplicate design cell")
        return index
    rates = grid(p["S11d"],"endpoint policy stage")
    moves = grid(p["S11e"],"endpoint policy")
    effects = grid(p["S11f"],"endpoint context contrast metric")
    guide = grid(p["S11g"],"endpoint medium contrast metric")
    policies = ("observed","no_medium","no_large","neither")
    for ep in ENDPOINTS[1:4]:
        for key in policies:
            a,b = (rates[ep,key,k] for k in ("base","full"))
            change = moves[ep,key]
            for code,field in (("tp","lost_tp"),("fp","removed_fp")):
                check(int(a[code])-int(change[field])==int(change["retained_"+code])==
                      int(b[code])-int(change["added_"+code]), (ep,key,code))
            near(int(a["tp"])+int(a["fn"]),int(b["tp"])+int(b["fn"]))
            for m in METRICS:
                near(float(b[m])-float(a[m]),change["delta_"+m])
            for r in (a,b):
                pr,rc = (float(r[f]) for f in METRICS[:2])
                near(2*pr*rc/(pr+rc),r["f1"])
        for m in METRICS:
            base,full = ([float(rates[ep,k,s][m]) for k in policies] for s in ("base","full"))
            for c,vals in (("base",base),("full",full),("recovery",[x-y for x,y in zip(full,base)])):
                a,b,d,e = vals
                terms = (b-a,d-a,e-a,((b-a)+(e-d))/2,((d-a)+(e-b))/2,e-d-b+a)
                for k,v in zip((*policies[1:],"medium","large","interaction"),terms,strict=True):
                    r = effects[ep,c,k,m]
                    near(r["delta"],v)
                    check(r["units"]==("18" if ep=="SwissTrees" else "NA"),"interval units")
            for label,x,y in (("active",0,2),("inactive",1,3)):
                calls = [float(guide[ep,label,k,m]["delta"]) for k in ("family","guide","total")]
                near(calls[0]+calls[1],calls[2])
                near(calls[2],base[y]-base[x])
    overlap = grid(p["S11h"],"policy endpoint label")
    for (policy, ep, label), r in overlap.items():
        base = overlap["observed",ep,label]
        check(r["original_joins"]==base["new_joins"] and policy in policies, "join count")
        old, new, b, root, extra, n = (int(r[k]) for k in ("original_joins","new_joins","original_in_base",
                                      "original_in_root","original_in_extra","original_in_full"))
        check(min(b,root,extra)>=0 and max(b+extra,n)<=old and root+extra==n and extra<=new,
              "join overlap")
        if policy=="observed":
            check(b==root==0 and n==old==new, "observed joins")
    totals = Counter()
    for r in p["S12e"]:
        old,new,ok,bad,rest = (int(r[k]) for k in ("original","switched","resolved","induced","remaining"))
        check(new==ok+bad and old-ok+bad==rest,"unbalanced name-switch tally")
        totals[r["phase"]]+=int(r["contrasts"])
    check(totals=={"final":700,"additional_large":100},"identifier contrasts")
    trees = grid(p["S12g"],"case arm family order tokens")
    for k,r in trees.items():
        heads,order,tokens = k[:3],k[3],k[4]
        check(r["follows_order"]=="1" and r["follows_tokens"]==str(int(order==tokens))
              and r["topology"]==trees[(*heads,order,order)]["topology"]
              and (r["topology"]==trees[(*heads,tokens,tokens)]["topology"])==(order==tokens),
              "aligned row order")
    check(len(trees)==32 and len({k[2] for k in trees})==4,"unrooted changes")
    switches = grid(p["S12e"], "phase kind mode arm switch")
    for r in p["S12i"]:
        v = switches[r["phase"],r["kind"],"phy",r["arm"],"T" if r["arm"]=="control" else "RT"]
        check(r["cases"]==v["contrasts"] and r["prior"]==v["remaining"], "ties and row order")
        focus = [x for x in p["S12h"] if all(x[k]==r[k] for k in ("phase","kind","arm"))]
        check(len(focus)==int(r["targeted"]) and int(r["not_retested"])==0, "tree scope")
        for k,h in (("prior","previous"),("resolved","resolved"),("induced","induced"),("remaining","remaining")):
            check(sum(int(x[h]) for x in focus)==int(r[k]),k+" switch counts")
        check(int(r["prior"])-int(r["resolved"])+int(r["induced"])==int(r["remaining"]),"switch arithmetic")
    alternatives = grid(p["S12j"],"dataset mode rule")
    for (d,m,_), r in alternatives.items():
        base = alternatives[d,m,"original"]
        check(int(base["predicted_cross_species_pairs"])+int(r["calls_added"])-int(r["calls_lost"])==
              int(r["predicted_cross_species_pairs"]),"pair turnover at length cutoff")
        near(int(r["pair_covered_genes"])/int(r["proteins"]),r["pair_gene_fraction"])
    tests = grid(p["S12k"],"mode endpoint rule")
    for (m,e,_), r in tests.items():
        base = tests[m,e,"original"]
        for measure in METRICS:
            near(float(r[measure])-float(base[measure]),r["R138_"+measure])
        for label,lost in (("tp","lost_tp"),("fp","removed_fp")):
            check(int(r["retained_"+label])+int(r[lost])==int(base["retained_"+label]),label+" balance")
    for r in p["S12f"]:
        n = dict(zip(ENDPOINTS,(12,4,49,15,12)))[r["endpoint"]]
        k = int(r["omitted"])
        check(int(r["subsets"])==sum(int(r[v]) for v in ("lower","ties","higher"))==
              (n if k==1 else n*(n-1)//2), "taxon omissions")
        check((float(r["minimum"])<0)==(int(r["lower"])>0) and
              (float(r["maximum"])>0)==(int(r["higher"])>0), "taxon range")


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


def deployments(p):
    mode = {(r["dataset"],r["mode"]):r for r in p["S14a"]}
    check(len(mode)==len(p["S14a"])==8 and
          all(r["match"]=="True" and int(r["cpus"])==32 and int(r["files"])>0
              and r["job"]!=r["prior_job"] for r in mode.values()),"fresh runs")
    for dataset in ("ob", "qfo", "three", "ygob"):
        s,h = (mode[dataset, m] for m in ("seq", "phy"))
        check(s["proteins"]==h["proteins"] and int(h["trees"])>0
              and (int(h["native_pairs"])>0 if dataset!="ygob" else h["native_pairs"]=="NA")
              and (int(s["group_pairs"])>0 if dataset=="qfo" else s["group_pairs"]=="NA"), dataset)
    evidence = [(r["dataset"],r["mode"],r["status"]) for r in p["S14b"]]
    check(evidence==[("qfo","seq","signal 11"),("qfo","seq","exit 1")],"incomplete Seq runs")
    check({(r["dataset"], r["mode"]) for r in p["S14c"]} ==
          {(d,m) for d in ("ob4","ob","three","ygob") for m in ("seq","phy")},
          "eligible downstream replays")
    check(all(r["eligible_pair"]=="0" for r in p["S14d"]), "excluded QfO")
    cases = {(r["block"],r["version"]):r for r in p["S14e"]}
    check(len(cases)==9 and len({r["job"] for r in cases.values()})==9,"startup blocks")
    for j,name in enumerate(("original","frozen","release")):
        for i,b in enumerate("ABC"):
            r = cases[b,name]
            check(int(r["position"]) == (j-i)%3 + 1,"rotation")
            for metric in ("cpu_s","wall_s"):
                t = float(r["recovery_"+metric])
                check((t==0)==(j==0), "recovery stage time")
                near(t+float(r["remaining_"+metric]),r[metric])
    for statistic in p["S14f"]:
        k = statistic["metric"]
        key = "task_peak_bytes" if k=="task_memory_peak_bytes" else k
        values = []
        for b in "ABC":
            x,y = (float(cases[b,statistic[c]][key]) for c in ("version","reference"))
            values.append(x/y)
            near(x/y, statistic[b])
        low,middle,high = sorted(values)
        near(middle,statistic["median"])
        near(low,statistic["minimum"])
        near(high,statistic["maximum"])
        near(min(high-middle,middle-low),statistic["mad"])


def head_to_head(p):
    names = ["OrthoHMM2-Seq", "OrthoFinder-Seq", "OrthoFinder-Phy", "OrthoHMM2-Phy"]
    plan = ((0,1,3,2), (1,2,0,3), (2,3,1,0), (3,0,2,1))
    rows = p["S15a"]
    costs = ("wall_s","cpu_s","task_memory_peak_bytes","peak_anon_bytes","peak_rss_bytes")
    extra = ("utilization","other_busy_cores","busy_siblings")
    by = {(r["block"],r["configuration"]):r for r in rows}
    check(len(by)==len(rows)==len({r["job"] for r in rows})==16,"direct window")
    for i,b in enumerate("ABCD"):
        for j,idx in enumerate(plan[i],1):
            r = by[b,names[idx]]
            check(int(r["position"])==j and r["run"]=="R1009-"+b.lower()+str(j),"direct order")
            check(all(float(r[f])>0 for f in costs),"timing")
            near(float(r["wall_s"])*32*float(r["utilization"]),r["cpu_s"])

    def summary(row,values):
        for k,v in zip("ABCD",values,strict=True):
            near(v,row[k])
        a,b,c,d = sorted(values)
        middle = (b+c)/2
        deviations = sorted(abs(t-middle) for t in values)
        for f,v in zip(("minimum","median","maximum","mad","n"),
                       (a,middle,d,sum(deviations[1:3])/2,4),strict=True):
            near(row[f],v)

    estimates = {(r["configuration"],r["metric"]):r for r in p["S15b"]}
    check(len(estimates)==len(p["S15b"])==32,"estimates")
    for cfg in names:
        for field in costs+extra:
            summary(estimates[cfg,field],[float(by[b,cfg][field]) for b in "ABCD"])
    ratios = {(r["numerator"],r["denominator"],r["metric"]):r for r in p["S15c"]}
    check(len(ratios)==len(p["S15c"])==15,"contrasts")
    for num,den in ((1,0),(2,3),(2,0)):
        for field in costs:
            r = ratios[names[num],names[den],field]
            values = [float(by[b,names[num]][field])/float(by[b,names[den]][field]) for b in "ABCD"]
            summary(r,values)
            check(int(r["above_one"])==sum(v>1 for v in values) and
                  int(r["below_one"])==sum(v<1 for v in values) and
                  int(r["equal"])==values.count(1),"directions")
    for (block,method),r in by.items():
        timing = [s for s in p["S15d"] if s["block"]==block and s["configuration"]==method]
        i = names.index(method)
        elapsed = i in (1,2)
        style = "stages_elapsed_s" if elapsed else "stages_wall_s"
        check(len(timing)==len({s["stage"] for s in timing})==(9,4,9,11)[i],"stage count")
        check(all(s["definition"]==style and s["job"]==r["job"] and s["position"]==r["position"]
                  and 0<=float(s["seconds"])<=float(r["wall_s"])+int(elapsed) for s in timing),"clocks")
        if elapsed:
            check(min(float(s["seconds"]) for s in timing)==0,"start timestamp")
    check(len(p["S15d"])==132,"total clocks")
    inventory = {(r["configuration"],r["field"]):r for r in p["S15e"]}
    check(len(inventory)==len(p["S15e"])==36,"direct inventory")
    first = {r["configuration"]:r["job"] for r in p["S1"] if r["block"] in ("A","1")
             and r["recovery"] in ("on","NA") and r["proteomes"]=="4"}
    check(set(first)==set(names),"original references")
    for (cfg,k),r in inventory.items():
        check(first[cfg]==r["reference_job"],"reference block")
        values = [r[b] for b in "ABCD"]
        check(len(set(values))==int(r["distinct"]) and values.count(r["reference"])==int(r["matching"]),
              (cfg,k,"matching"))
        check(r["reference_job"] not in {x["job"] for x in rows},"reused observation")
        if k=="genes":
            check(set(values)=={"73266"},"gene count")
    for k in ("pair_set","rooted_topology","tree","pairs","mcl","partition"):
        check((names[2],k) in inventory,("OrthoFinder field",k))
    original = p["S15g"][0]
    check(len(p["S15g"])==4 and original["block"]=="A" and len(p["S15f"])==8,"species trees")
    for b,r in zip("ABCD",p["S15g"],strict=True):
        job = by[b,names[2]]["job"]
        check(r["block"]==b and r["source_job"]==job and r["tree"]==inventory[names[2],"tree"][b],
              "species tree file")
        check(int(original["columns"])-int(r["removed"])+int(r["added"])==int(r["columns"]),
              "site-pattern counts")
        check(all(float(r["edge_"+str(i)])>0 for i in range(1,7)),"branch lengths")
        matches = [s for s in p["S15f"] if s["block"]==b]
        check({s["stage"] for s in matches}=={"Sequences_ids","Alignments_ids"},"family lists")
        for s in matches:
            check(s["source_job"]==job and s["missing"]==s["new"]==s["unequal_ungapped"]=="0",
                  "family identity")
            base, = [a for a in p["S15f"] if a["stage"]==s["stage"] and a["block"]=="A"]
            check(s["files"]==base["files"] and (s["unequal"]=="0")==
                  (s["canonical_sha256"]==base["canonical_sha256"]),"family file hashes")
    for key in ("tree","alignment","patterns"):
        check(len({s[key] for s in p["S15g"]})==3,("species variation",key))


def gene_scores(p):
    prior = {(r["configuration"],r["arm"]):r for r in p["S5a"] if r["endpoint"]=="OrthoBench"}
    local = {(r["configuration"],r["arm"]):r for r in p["S16a"]}
    check(set(prior)==set(local) and len(local)==12,"membership scope")
    rates = {(r["configuration"],r["arm"],r["singletons"]):r for r in p["S16b"]}
    for k,r in local.items():
        for column in ("groups","assigned","overlap"):
            check(prior[k][column]==r[column],column)
        if k[0]=="Broccoli":
            check(r["overlap"]=="385" and r["reference_overlap"]=="2"
                  and r["reason"]=="overlap","multiple assignments")
            continue
        check(r["overlap"]=="0" and r["reason"]=="eligible",k)
        for mode in ("retain","omit"):
            item = rates[(*k,mode)]
            for m in METRICS:
                near(item["pair_"+m],prior[k][m])
            near(float(item["pair_recall"])+float(item["self_credit"])+float(item["assignment_credit"]),
                 item["recall"])
            if not int(r["singletons"]):
                for column in ("precision","recall","missing_genes","fission"):
                    near(item[column],rates[(*k,"retain")][column])
    check(len(rates)==22,"partitions")
    differences = {}
    for r in p["S16c"]:
        name,mode,m = (r[k] for k in ("configuration","singletons","metric"))
        for arm in ("control","recovery"):
            near(r[arm],rates[name,arm,mode][m])
        near(float(r["recovery"])-float(r["control"]),r["change"])
        check(int(r["samples"])==sum(int(r[k]) for k in ("positive","negative","tied"))==20000
              and float(r["low"])<=float(r["high"])
              and float(r["leave_min"])<=float(r["leave_max"]),m)
        differences[name,mode,m] = r
    check(len(differences)==16,"paired changes")
    for name in ("OrthoHMM2-Seq","OrthoHMM2-Phy"):
        x = [r for r in p["S16d"] if r["configuration"]==name]
        axes = ("lower","same","higher")
        check(sum(int(r["anchors"]) for r in x)==1895 and
              {(r["hit_direction"],r["out_direction"]) for r in x}=={(i,j) for i in axes for j in axes},name)
        for r in x:
            near(float(r["via_true"])+float(r["via_false"]),r["pair_precision"])
            check(int(r["purity_gained"])+int(r["purity_lost"])<=int(r["anchors"]),"excess members")
        for m in ("precision","recall","pair_precision","pair_recall"):
            near(sum(float(r[m]) for r in x),differences[name,"retain",m]["change"])
        for arm,k in (("control","old_singletons"),("recovery","new_singletons")):
            near(sum(int(r[k]) for r in x),1895*float(rates[name,arm,"omit"]["missing_genes"]))
    for r in p["S16e"]:
        total = int(r["total"])
        which = r["configuration"],r["singletons"]
        for prefix,m in (("gene","precision"),("pair","pair_precision")):
            ref = differences[(*which,m)]
            signs = ("positive","negative","tied")
            check(total==sum(int(r[prefix+"_"+k]) for k in signs),"incomplete signs")
            if r["analysis"]=="bootstrap":
                check(total==20000 and all(ref[k]==r[prefix+"_"+k] for k in signs),which)
            else:
                check(total==70 and r["analysis"]=="omit_one","family omissions")
                if float(ref["leave_min"])>0:
                    check(r[prefix+"_positive"]=="70","loss on deletion")
                if float(ref["leave_max"])<0:
                    check(r[prefix+"_negative"]=="70","gain on deletion")
        for event,a,b in (("pair_up_gene_down","pair_positive","gene_negative"),
                          ("pair_down_gene_up","pair_negative","gene_positive")):
            check(max(0,int(r[a])+int(r[b])-total)<=int(r[event])<=min(int(r[a]),int(r[b])),event)
    seen = set()
    for r in p["S16f"]:
        name = r["configuration"]
        joins = dict(OF3_Align_ST=4,OF3_DB=2,OF3_Linear=1)
        check(r["species"]=="15" and int(r["joins"])==joins[name],name)
        key = (r["species_in_size"],r["apply_mask"])
        match = abs(float(r["precision_change"]))<=.000005+1e-14
        check(int(r["measures"])==7 and int(r["agree"])==6+match
              and r["different"]==("none" if match else "precision"),key)
        seen.add((name,*key))
    check(seen=={(x,k,b) for x in joins for k in ("15","12") for b in ("0","1")},"readback scope")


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
    deployments(tables)
    gene_scores(tables)
    head_to_head(tables)
    joint_changes(tables)
    yeast(tables)
    yeast_mix(tables)
    invariants(tables)
    result = dict(worksheets=len(tables), rows=sum(map(len, tables.values())), cells=total,
                  sha256={suffix: sha256((out / (NAME + suffix)).read_bytes()).hexdigest()
                          for suffix in (".xlsx", ".zip")})
    (out / "evidence").mkdir(exist_ok=True)
    (out / "evidence/tables.json").write_text(json.dumps(result, indent=2) + "\n")
    print(result)


if __name__ == "__main__":
    main(Path(sys.argv[1]))
