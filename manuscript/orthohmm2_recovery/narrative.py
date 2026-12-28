"""Recalculate quantitative prose from the reader-facing TSV archive, not the plotting code."""
from collections import Counter, defaultdict
import csv
from io import StringIO
import json
import math
from pathlib import Path
import re
from statistics import median
import sys
from zipfile import ZipFile


OH, OF = "OrthoHMM2-Phy", "OrthoFinder-Phy"
SEQ, OFSEQ = "OrthoHMM2-Seq", "OrthoFinder-Seq"
OB, VG, SW, TF = "OrthoBench", "VGNC", "SwissTrees", "TreeFam-A"
THREE = "Three Kingdoms"
TOKEN = re.compile(r"(?<![\w.])[+-]?(?:\d{1,3}(?:,\d{3})+|\d+)(?:\.\d+)?(?!\w|\.\d)")


def require(ok, evidence):
    if not ok:
        raise ValueError(evidence)


def load(out):
    with ZipFile(out / "Supplementary_Tables.zip") as z:
        return {name[6:-4]: list(csv.DictReader(StringIO(z.read(name).decode()), delimiter="\t"))
                for name in z.namelist() if name.startswith("Table_")}


class Ledger:
    def __init__(self, out):
        self.data = load(out)
        parts = defaultdict(list)
        for r in json.loads((out / "layout/review.json").read_text(encoding="utf-8")):
            parts[r["part"]].append(r["value"])
        self.tokens = {i: TOKEN.findall(" ".join(words).replace("\u2212", "-")) for i, words in parts.items()}
        self.evidence = []

    def rows(self, table, **criteria):
        return [r for r in self.data[table] if all(r[k] == str(v) for k, v in criteria.items())]

    def one(self, table, **criteria):
        values = self.rows(table, **criteria)
        require(len(values) == 1, ("ambiguous selection", table, criteria, len(values)))
        return values[0]

    def cite(self, part, table, description, *values, style="points"):
        # Negative changes described as losses are supplied as positive magnitudes.
        formats = {"points": ".2f", "rate": ".3f", "ratio": ".2f", "one": ".1f",
                   "count": ",.0f", "percent": ".1f"}
        multiplier = 100 if style in {"points", "percent"} else 1
        for v in values:
            x = float(v)
            require(math.isfinite(x) and (style != "count" or x.is_integer()), (description, v))
            target = format(x * multiplier, formats[style])
            self.evidence.append(dict(part=part, table=table, calculation=description,
                                      statistic=style, source_value=v, rendered=target))

    def verify(self, out):
        # Check multiplicities and the actual order of all decimal findings in each paragraph.
        by_part = defaultdict(list)
        for r in self.evidence:
            require(all(k in self.data for k in r["table"].split()), ("source", r))
            by_part[r["part"]].append(r["rendered"])
        for part, wanted in sorted(by_part.items()):
            actual = self.tokens[part]
            missing = Counter(wanted) - Counter(actual)
            require(not missing, ("number missing", part, missing, actual))
            decimals = lambda a: [x for x in a if "." in x]
            # A source-code parameter, not an estimate: OrthoFinder 3.1.5, __init__.py g_mclInflation.
            constants = ["1.2"] if part == 92 else []
            require(constants + decimals(wanted) == decimals(actual), ("order", part, decimals(wanted), decimals(actual)))
        dest = out / "evidence" / "Narrative_numbers.tsv"
        dest.parent.mkdir(exist_ok=True)
        with dest.open("w", encoding="utf-8", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=list(self.evidence[0]), delimiter="\t", lineterminator="\n")
            writer.writeheader()
            writer.writerows(self.evidence)
        print(len(self.evidence), "quantities in", len(by_part), "text blocks")


def comparisons(c):
    one, cite = c.one, c.cite

    def method(m, panel="recovery"):
        return one("S4a", panel=panel, configuration=m)

    methods = c.rows("S4a", panel="recovery")
    require(len(methods) == 10 and {r["configuration"] for r in methods
            if r["primary_joint_frontier"] == "True"} == {OH, OF}, "frontier")
    for metric, first in [("mean_F1", OF), ("dataset_balanced_F1", OF),
                          ("primary_mean_F1", OF), ("OrthoBench_F1", OH)]:
        ranked = [r["configuration"] for r in sorted(methods, key=lambda r: -float(r[metric]))]
        pos = 1 if metric == "OrthoBench_F1" else 2 if metric == "primary_mean_F1" else 3
        require(ranked[0] == first and ranked[pos - 1] == OH, (metric, ranked))
    for i in [10, 68]:
        for m in [SEQ, OH]:
            cite(i, "S4a", m + " control and recovery", method(m, "control")["mean_F1"], method(m)["mean_F1"])
    cite(10, "S4a", "OrthoBench leader and mean leader", method(OH)["OrthoBench_F1"], method(OF)["mean_F1"])
    for m in [SEQ, OH]:
        cite(68, "S4a", m + " average ranks", method(m, "control")["mean_rank"], method(m)["mean_rank"], style="one")
    for m in [SEQ, OH]:
        r = one("S4b", configuration=m, other="control", metric="mean_F1")
        cite(68, "S4b", m + " improvement, conditional limits", r["low"], r["high"])
        for a in c.rows("S6a", study="principal", mode=m[-3:].lower()):
            require(float(a["recall_delta"]) > 0 and min(float(a[k + "_delta"]) for k in ("precision", "f1")) >= 0,
                    ("development guard", a))

    for m in [SEQ, OH]:
        row = one("S4c", configuration=m, other="control", metric="mean_F1", at_most=2)
        require(float(row["minimum"]) > 0 and row["total"] == row["better"], ("omission", m))
    r = one("S4d", configuration=OH, endpoint=SW, at_most=2)
    cite(68, "S4d", "SwissTrees Phy precision decreases, all subsets",
         int(r["total"]) - int(r["precision_ok"]), r["total"], style="count")

    paired = [one("S4e", configuration=m) for m in (SEQ, OH)]
    require(all(r["higher_mean"]==r["draws"] for r in paired), "joint resample mean F1")
    cite(68, "S4e", "Draws and counts preserving all precision values",
         paired[0]["draws"], *(r["precision"] for r in paired), style="count")

    def maximum(mode, cost, guard=1):
        return one("S13a", mode=mode, reference="initial", keep_f1=guard, outcome="mean_F1", cost_limit=cost)

    for mode in ["phy", "seq"]:
        cite(68, "S13a", mode + " complete screens, settings", maximum(mode, "open", 0)["entries"], style="count")
    open_phy = maximum("phy", "open")
    cite(68, "S13a", "Phy precision check on, off, and required loss",
         maximum("phy", "zero")["best"], open_phy["best"], open_phy["lowest_cost_at_best"])
    require(maximum("seq", "open")["best"] == maximum("seq", "zero")["best"], "Seq limits")
    cite(68, "S13a", "Seq maximum", maximum("seq", "zero")["best"])
    for m in [OF, "Broccoli"]:
        cite(71, "S4a", m + " mean", method(m)["mean_F1"])
        cite(71, "S4a", m + " rank", method(m)["mean_rank"], style="one")
    r = one("S4b", configuration=OH, other=OF, metric="primary_mean_F1")
    cite(71, "S4a S4b", "primary means and difference limits",
         method(OH)["primary_mean_F1"], method(OF)["primary_mean_F1"], r["low"], r["high"])
    for m in [OF, OH]:
        cite(72, "S4a", m + " VGNC and SwissTrees", method(m)["VGNC_F1"], method(m)["SwissTrees_F1"])
    cite(72, "S4a", "TreeFam-A F1", method(OF)["TreeFam-A_F1"], method(OH)["TreeFam-A_F1"])
    r = one("S5a", configuration=OH, arm="recovery", endpoint=TF)
    cite(72, "S5a", "TreeFam-A precision and recall", r["precision"], r["recall"])
    for m in ["SonicParanoid", OFSEQ, OF, OH]:
        cite(72, "S4a", m + " marker F1", method(m)[THREE + "_F1"])
    cite(75, "S4a", "OrthoBench F1", *(method(m)["OrthoBench_F1"] for m in [OH, OF, SEQ]))
    for metric in ["precision", "recall", "f1"]:
        r = one("S6d", endpoint=OB, configuration=OH, other=OF, metric=metric)
        cite(75, "S6d", "OrthoBench difference in " + metric + ", stated magnitude and signed limits",
             abs(float(r["delta"])), r["low"], r["high"])
    family = c.rows("S6c", panel="recovery")
    outcomes = Counter(r["winner"] for r in family)
    require(outcomes["tie"] == 10 and min(family, key=lambda r: float(r["omit_delta"]))["label"] == "RefOG025",
            "omission identity")
    cite(75, "S6c", "Families evaluated, higher, lower", len(family), outcomes["oh"], outcomes["of"], style="count")
    for panel in ["recovery", "control"]:
        r = one("S6c", panel=panel, label="RefOG025")
        cite(77, "S6c", panel + " absolute lead without RefOG025", abs(float(r["omit_delta"])))
    for i, label in [(76, "RefOG049"), (77, "RefOG025")]:
        a, b, f = [one("S6e", label=label, arm=k) for k in ("control", "recovery", "peer")]
        require(b["tp"] == f["tp"] and int(f["fp"]) == int(f["added_genes"]) * int(f["n"]), label)
        numbers = [a["tp"], b["tp"], int(b["tp"]) - int(a["tp"])] if i == 76 else [
            b["tp"], b["n"], f["added_genes"], f["fp"]]
        cite(i, "S6e", label + " pair and group counts", *numbers, style="count")

    for key in ("pair_precision","precision"):
        values = [one("S16c",configuration=method,singletons="retain",metric=key)["change"]
                  for method in (SEQ,OH)]
        require(all((1 if key=="pair_precision" else -1)*float(x)>0 for x in values),key)
        cite(76, "S16c", "OrthoBench precision change, absolute, "+key, *map(lambda v:abs(float(v)),values))
    same = one("S16d",configuration=OH,hit_direction="higher",out_direction="same")
    outside = one("S16d",configuration=OH,hit_direction="same",out_direction="higher")
    require(int(same["purity_gained"])==int(same["purity_lost"])==0 and
            int(outside["purity_lost"])==int(outside["anchors"]),"change in gene purity")
    cite(76, "S16d", "Phy genes with more reference or only outside partners",
         same["anchors"],outside["anchors"],style="count")
    for name in (SEQ,OH):
        for rule in ("retain","omit"):
            row = one("S16e",configuration=name,analysis="omit_one",singletons=rule)
            require(row["total"]==row["pair_up_gene_down"]=="70","paired reversals")


def searches(c):
    one, cite = c.one, c.cite
    for metric in ["homology_recall", "f1", "recall", "precision"]:
        r = one("S10e", condition="overall", metric=metric)
        cite(61, "S10e", metric + " HMM then DIAMOND", r["hmm"], r["diamond"])
        if metric == "f1":
            cite(61, "S10e", "difference with adjusted limits", r["delta"], r["adjusted_low"], r["adjusted_high"])
    for condition in ["divergent", "divergent_turnover", "uneven_taxa"]:
        cite(62, "S10e", condition + " absolute gap",
             abs(float(one("S10e", condition=condition, metric="f1")["delta"])))
    support = c.rows("S10f", condition="overall", axis="direct")
    total = sum(int(r["hmm_tp"]) for r in support)
    for axis, part in [("direct", "neither"), ("path", "arm_hits")]:
        r = one("S10f", condition="overall", axis=axis, part=part)
        cite(62, "S10f", part + " and all true HMM-only pairs", r["hmm_tp"], total, style="count")


def attribution(c):
    one, cite = c.one, c.cite
    for endpoint, i in [(VG, 65), (TF, 66)]:
        by_reason = {r["reason"]: int(r["misses"]) for r in c.rows("S8b", endpoint=endpoint)}
        a = one("S8a", endpoint=endpoint, block="search", stage="significant")
        final = one("S8a", endpoint=endpoint, block="control", stage="final")
        require(sum(by_reason.values()) == int(final["missing"]), ("origins", endpoint))
        if i == 65:
            cite(i, "S8a", "total, direct, called, missed, early and final false positives",
                 a["references"], a["supported"], final["supported"], final["missing"],
                 one("S8a", endpoint=endpoint, block="control", stage="pre_refine")["fp"], final["fp"], style="count")
        else:
            cite(i, "S8a S8b", "misses, clustered separately, candidate, duplication", final["missing"],
                 by_reason["different_leiden"], sum(by_reason[k] for k in ["membership", "root_split", "duplication"]),
                 by_reason["duplication"], style="count")
        x = by_reason["copy_or_refinement"]
        cite(i, "S8b", "separated early or late, late only", x + by_reason["transient_cluster"], x, style="count")
        r = one("S6a", study="principal", mode="phy", setting=endpoint)
        if i == 65:
            cite(67, "S6a", "VGNC recall", r["recall_control"], r["recall_recovery"])
            require(int(r["lost_tp"]) == 7 and int(r["added_fp"]) == 0, r)
            island = sum(int(z["tp"]) for z in c.rows("S8c", source="hmm_island", endpoint=VG))
            cite(67, "S6a S8c", "true additions and isolated subset", r["added_tp"], island, style="count")
        else:
            cite(67, "S6a", "TreeFam-A additions and removals",
                 r["added_tp"], r["added_fp"], r["lost_tp"], r["removed_fp"], style="count")
            cite(67, "S6a", "TreeFam-A precision gain", r["precision_delta"])
    for ep in [VG, TF]:
        first, last = (one("S6f", endpoint=ep, mode="phy", axis="precision", order=x)
                       for x in ("most", "least"))
        require(first["first_loss_n"] == last["first_loss_n"], "unequal pooled error limits")
        cite(67, "S6f", ep + " error replacements needed to lose precision", first["first_loss_n"], style="count")
    for endpoint in [OB, SW]:
        f = lambda value: one("S9a", endpoint=endpoint, cell=value)["f1"]
        e = one("S9b", endpoint=endpoint, metric="f1")
        if endpoint == OB:
            cite(77, "S9a", "OrthoBench before trees", f("seq"), f("expanded_closure"))
        cite(77, "S9a", endpoint + " original, expanded", f("original_phy"), f("expanded_phy"))
        if endpoint == OB:
            cite(77, "S9b", "detachment and loss from family inputs", e["satellite"], -float(e["family"]))
        else:
            cite(77, "S9b", "SwissTrees species tree", e["guide"])
    for arm in ["original", "expanded"]:
        r = one("S9e", dataset="qfo", arm=arm)
        require(int(r["shared_exact_markers"]) == 3, r)
        cite(77, "S9e", arm + " guide markers", r["markers"], style="count")
    for n in [1, 4]:
        r = one("S9f", dataset="qfo", minimum=n, unit="split")
        vals = [r["retained"]] if n == 4 else []
        cite(77, "S9f", "shared and available splits, minimum " + str(n), *vals, r["shared"], r["per_tree"],
             style="count")
    split = c.rows("S9g", endpoint=SW, before="expanded_original_guide", after="expanded_phy")
    require(len(split) == 4 and all(r["changed_true"] == r["delta_tp"] for r in split)
            and not any(int(r["delta_tp"]) for r in split if r["coverage"] in ("unmapped", "four_plus")), split)
    cite(77, "S9g", "true SwissTrees pairs gained with the expanded guide",
         sum(int(r["delta_tp"]) for r in split), style="count")
    for policy in ["observed", "no_large"]:
        r = one("S11e", endpoint=VG, policy=policy)
        cite(77, "S11e", "VGNC recall gain, " + policy, r["delta_recall"])
    for ep in [VG, SW]:
        r = one("S11h", policy="no_large", endpoint=ep, label="positive")
        if ep == SW:
            require(int(r["original_in_base"]) == 0, "SwissTrees overlap")
        else:
            cite(77, "S11h", "VGNC joins already recovered without a split", r["original_in_base"], style="count")
        cite(77, "S11h", ep + " true joins under original policy", r["original_joins"], style="count")
    for policy in ["observed", "no_large"]:
        r = one("S11d", endpoint=VG, policy=policy, stage="full")
        cite(77, "S11d", "VGNC errors with recovery, " + policy, r["fp"], style="count")
    r = one("S9h", dataset="qfo", endpoint=VG, arm="recovery")
    cite(77, "S9h", "joint gene tree and total reported QfO pairs", r["tree"], r["predicted"], style="count")
    cite(77, "S9h", "fraction in a joint gene tree", int(r["tree"])/int(r["predicted"]))
    cite(77, "S9h", "single copy and joins", r["single_copy"], r["joined"], style="count")
    sources = [one("S9i", dataset="qfo", endpoint=VG, arm="recovery", route=k)
               for k in ("hmm_complement", "hmm_island")]
    counts = [int(a["predicted"]) for a in sources]
    require(sum(counts) == int(r["joined"]), "QfO join sources")
    cite(77, "S9i", "complementary families and isolated copies", *counts, style="count")


def transfer(c):
    one, cite = c.one, c.cite
    for mode in ["seq", "phy"]:
        r = one("S6a", mode=mode, study="Zombi_70", setting="all")
        for i in [10, 80]:
            cite(i, "S6a", mode + " simulated F1 gain", r["f1_delta"])
    x = one("S10b", panel="final", metric="f1", mode="phy", condition="all", arm="recovery")
    cite(80, "S6a S10b", "simulated Phy control, recovery, OrthoFinder and paired difference",
         r["f1_control"], x["OrthoHMM2"], x["OrthoFinder3"], x["delta"], x["low"], x["high"])
    cite(80, "S6a", "precision loss at high divergence",
         -float(one("S6a", study="Zombi_70", setting="divergent", mode="phy")["precision_delta"]))
    s, p = [one("S6a", mode=m, study="Zombi_10", setting="all") for m in ("seq", "phy")]
    cite(80, "S6a", "larger cases, Phy F1, Seq recall loss, Seq F1", p["f1_delta"],
         -float(s["recall_delta"]), s["f1_delta"])
    y = one("S6a", study="YGOB", mode="phy", setting="all")
    f = one("S5c", arm="orthofinder_full")
    cite(80, "S6a", "yeast pillars, net true and false additions", y["n"],
         int(y["added_tp"]) - int(y["lost_tp"]), int(y["added_fp"]) - int(y["removed_fp"]), style="count")
    added = one("S5k", scope="full", mode="phy", move="added")
    require(all(float(y[k]) == 0 for k in ("removed_fp", "lost_tp")), "net vs added")
    cite(80, "S5k", "cross-pillar additions with a reference singleton", added["touching_singleton"], style="count")
    cite(80, "S6a", "yeast precision loss with limits and recall gain",
         -float(y["precision_delta"]), y["precision_low"], y["precision_high"], y["recall_delta"])
    for key in ["precision", "recall", "f1"]:
        cite(80, "S6a S5c", "yeast " + key, y[key + "_recovery"], f[key])
    paired = one("S5h", scope="full", mode="phy", reference="orthofinder", metric="f1")
    require(math.isclose(float(y["f1_recovery"])-float(f["f1"]),float(paired["delta"]),
                         rel_tol=0,abs_tol=1e-12), "YGOB paired comparison")
    cite(80, "S5h", "Phy yeast F1 difference from OrthoFinder with paired limits",
         paired["delta"], paired["low"], paired["high"])
    exact = one("S5d", panel="union")
    cite(80, "S5d", "yeast genes identical to development sequences", exact["queries"], style="count")
    require(int(exact["pillars"]) == 10, "number of pillars with identical matches")
    for mode in ("phy", "seq"):
        y0, y1 = [one("S5g", mode=mode, scope=a) for a in ("full", "drop_pillar")]
        require(all(y0[k] == y1[k] for k in ("added_tp", "added_fp")), "omitting identical matches")
    ys = one("S5e", unit="gene")
    missed = sum(int(a["labeled"]) + int(a["unlabeled"])
                 for a in c.rows("S5i", unit="gene", exact="1", corrected="0"))
    cite(96, "S5e S5i", "yeast screen: positive genes, total, missed exact",
         ys["after"], ys["total"], missed, style="count")

    sample = dict(scope="shared48", taxa=50)
    for table, name, keys in [("S11a", "vs_control", (("phy", "recall"), ("phy", "precision"))),
                              ("S11b", "no_large_minus_observed", (("phy", "f1"), ("seq", "precision")))]:
        for mode, metric in keys:
            r = one(table, **sample, mode=mode, arm="recovery", contrast=name, measure=metric)
            sign = -1 if metric == "precision" else 1
            cite(80, table, name + " " + mode + " " + metric + " magnitude", sign * float(r["mean"]))
    t = one("S11c", **sample, event="added", source="all")
    require(t["fp"] == one("S11c", **sample, event="added", source="hmm_complement")["fp"], "nested errors")
    cite(80, "S11c", "nested false additions", t["fp"], style="count")
    one_cpu = c.rows("S12a", kind="one")
    require(len(one_cpu) == 8 and all(r["calls"] == "0" for r in one_cpu), "CPU comparisons")
    g = one("S12a", kind="genes", panel="final", mode="phy", arm="recovery")
    require(g["hits"] == "0", "renamed hits")
    cite(95, "S12a", "CPU comparisons and gene ID sensitivity", sum(int(r["paired"]) for r in one_cpu),
         g["calls"], g["paired"], style="count")
    for kind in ("genes", "matched"):
        rt = one("S12e", phase="final", mode="phy", arm="recovery", kind=kind, switch="RT")
        require(rt["contrasts"] == g["paired"] and rt["base_changed"] == g["calls"]
                and rt["induced"] == "0"
                and int(rt["resolved"]) + int(rt["remaining"]) == int(rt["original"]),
                "paired identifier interventions")
        pair = rt["resolved"], rt["original"]
        if kind == "genes":
            forward = pair
            cite(95, "S12e", "resolved and original pair differences", *pair, style="count")
        else:
            require(pair == forward, "reverse intervention")
        totals = one("S12i", phase="final", kind=kind, arm="recovery")
        require(totals["prior"] == rt["remaining"] == totals["resolved"] == "5"
                and totals["induced"] == totals["remaining"] == totals["not_retested"] == "0",
                "gene order residuals")
    counts = one("S12j", dataset="qfo", mode="phy", rule="inclusive")
    cite(95, "S12j", "Phy additions and losses on QfO",
         int(counts["calls_added"])+int(counts["calls_lost"]), style="count")
    for ep in ("VGNC", "SwissTrees", "TreeFam-A"):
        t = one("S12k", mode="phy", endpoint=ep, rule="inclusive")
        require(float(t["R138_precision"]) == float(t["R138_recall"]) == 0, "QfO rates")



def speed(c):
    one, cite = c.one, c.cite
    changes, comparisons = {}, {}
    drift, memory = [], defaultdict(list)
    for size in [4, 8, 12]:
        for mode in ["Seq", "Phy"]:
            controls = []
            for window, blocks in [("earlier", "123"), ("later", "ABC")]:
                earlier = window == "earlier"
                pair = []
                for block in blocks:
                    group = dict(proteomes=size, block=block, window=window)
                    a = one("S1", **group, configuration="OrthoHMM2-" + mode, recovery="off")
                    b = one("S1", **group, configuration=("OrthoFinder-" if earlier else "OrthoHMM2-") + mode,
                            recovery="NA" if earlier else "on")
                    pair.append((a, b))
                controls.append(median(float(a["wall_s"]) for a, _ in pair))
                for k in ["wall_s", "cpu_s", "task_memory_peak_bytes"]:
                    ratios = [float(b[k]) / float(a[k]) for a, b in pair]
                    if earlier and k == "wall_s":
                        if mode == "Seq":
                            require(min(ratios) > 1, ratios)
                        if mode == "Phy" and size == 12:
                            require(sum(abs(q - 1) < .04 for q in ratios) == 2, ratios)
                        comparisons[mode, size] = median(ratios)
                    elif not earlier:
                        changes[mode, size, k] = median(ratios) - 1
                if earlier and mode == "Phy":
                    for j in (0, 1):
                        memory[j].append(median(float(ab[j]["task_memory_peak_bytes"]) / 2**30 for ab in pair))
            drift.append(controls[1] / controls[0])

    for mode in ["Seq", "Phy"]:
        cite(83, "S1", mode + " paired median time ratios, OrthoFinder / OrthoHMM2",
             *(comparisons[mode, size] for size in [4, 8, 12]), style="ratio")
    for j, m in enumerate([OH, OF]):
        cite(83, "S1", m + " range of median task memory, GiB", min(memory[j]), max(memory[j]), style="ratio")
    cite(83, "S1", "Seq 4 paired later changes in wall, CPU and memory",
         *(changes["Seq", 4, k] for k in ["wall_s", "cpu_s", "task_memory_peak_bytes"]), style="percent")
    cite(83, "S1", "largest remaining median wall increase",
         max(v for (m, n, k), v in changes.items() if k == "wall_s" and (m, n) != ("Seq", 4)), style="percent")
    cite(83, "S1", "control medians only, later / earlier", min(drift), max(drift), style="ratio")

    def startup(build):
        q = one("S14f", version=build, reference="original", metric="wall_s")
        paired = []
        for block in "ABC":
            a, b = (one("S14e", version=v, block=block) for v in (build,"original"))
            paired.append(float(a["wall_s"]) / float(b["wall_s"]))
        value = median(paired)
        require(math.isclose(value, float(q["median"]), abs_tol=1e-12), "startup timing")
        return value-1

    cite(83, "S14f", "Seq 4 paired wall increases over control, frozen and later",
         startup("frozen"), startup("release"), style="percent")
    cite(83, "S14e", "Median combined wall seconds in extra stages",
         *(median(float(r["recovery_wall_s"]) for r in c.rows("S14e",version=v))
           for v in ("frozen","release")), style="ratio")
    times = {}
    for method in (SEQ, OFSEQ, OH, OF):
        t = [float(one("S15a", configuration=method, block=block)["wall_s"]) for block in "ABCD"]
        times[method] = t
        require(math.isclose(median(t),float(one("S15b", configuration=method, metric="wall_s")["median"])),
                "four-proteome time")
        cite(83, "S15a S15b", method + " median minutes with recovery in the comparison",
             median(t)/60, style="ratio")
    for num,den in ((OFSEQ,SEQ),(OF,OH)):
        ratios = [a/b for a,b in zip(times[num],times[den],strict=True)]
        values = [median(ratios),min(ratios),max(ratios)]
        reported = one("S15c", numerator=num, denominator=den, metric="wall_s")
        for v,k in zip(values,("median","minimum","maximum"),strict=True):
            require(math.isclose(v,float(reported[k]),abs_tol=1e-12), "direct ratio")
        cite(83, "S15a S15c", num + " divided by " + den + ", block median and limits",
             *values,style="ratio")
    loads = [float(r["other_busy_cores"]) for r in c.data["S15a"]]
    require(len(loads)==16 and 0<=min(loads)<=max(loads)<=192, "busy logical CPUs")
    cite(83, "S15a", "Mean other busy logical CPUs, minimum and maximum over runs",
         min(loads), max(loads), style="one")
    require(len(c.data["S14a"]) == 8 and all(r["match"] == "True" for r in c.data["S14a"])
            and [(r["dataset"], r["status"]) for r in c.data["S14b"]] ==
            [("qfo","signal 11"), ("qfo","exit 1")], "completed and failed deployment runs")
    require(len(c.data["S2a"]) == 6 and all(r["differences"] == "0" for r in c.data["S2a"]), "speed replays")
    cite(84, "S3", "OrthoFinder unique pairs", *(one("S3", proteomes=n)["distinct_pairs"] for n in (8, 12)),
         style="count")

    alignments = [one("S15f", block=b, stage="Alignments_ids") for b in "ABCD"]
    differences = [int(r["unequal"]) for r in alignments[1:]]
    branches = c.data["S15g"]
    distinct = {tuple(r["edge_"+str(i)] for i in range(1,7)) for r in branches}
    require(len(distinct)>1 and all(r["unequal_ungapped"]=="0" for r in alignments),"gap placement")
    require(len({r["files"] for r in alignments})==1,"file inventory")
    pairs = one("S15e",configuration=OF,field="distinct_pairs")
    require(pairs["distinct"]=="1" and one("S15e",configuration=OF,field="rooted_topology")["distinct"]=="1",
            "OrthoFinder species topology and pairs")
    cite(84, "S15e S15f S15g", "Differing gap placements, families and native pairs",
         min(differences), max(differences), alignments[0]["files"], pairs["A"], style="count")

    def duration(method, col="elapsed_s"):
        r = c.rows("S2c", method=method, status="validated")
        require(len(r) == 3, method)
        return median(float(s[col]) for s in r)

    v1, seq, phy = (duration(m) for m in ("original", "sensitive", "phylogeny"))
    cite(85, "S2c", "bacterial median seconds and ratios", duration("original", "search_s"),
         duration("sensitive", "search_s"), v1, seq, phy, v1 / seq, v1 / phy, style="ratio")


def coverage(c):
    one, cite = c.one, c.cite
    for m in (OH, OF):
        r = one("S7a", configuration=m, metric="EC")
        cite(88, "S7a", m + " submitted pairs", r["pairs"], style="count")
        counts = c.rows("S7c", configuration=m)
        cite(88, "S7c", m + " coverage",
             sum(int(s["covered"]) for s in counts) / sum(int(s["proteins"]) for s in counts))
    for metric, configs in [("EC", [OH, OF]), ("GO", [OH, OF]), ("FAS", ["ProteinOrtho"])]:
        cite(88, "S7a", metric + " mean", *(one("S7a", configuration=m, metric=metric)["score"]
                                           for m in configs), style="rate")
    r = one("S7a", configuration=OF, metric="EC")
    require(r["changed"] == "0", "different EC score")
    cite(89, "S7a", "EC intersection", r["shared"], style="count")
    cite(89, "S7a", "EC mean on common pairs", r["common_mean"], style="rate")
    cite(89, "S7a", "EC fraction shared", r["phy_fraction"], r["fraction"])
    cite(89, "S7a", "EC means on method-specific subsets", r["phy_other_mean"], r["other_mean"], style="rate")
    joins = c.rows("S8c", endpoint=SW, source="hmm_complement")
    absent = one("S8c", endpoint=SW, source="hmm_complement", support="neither")
    cite(92, "S8c", "all complementary joins, no direct hit, SwissTrees true positives without hit",
         sum(int(s["added"]) for s in joins), absent["added"], absent["tp"], style="count")
    ratio = one("S8d", endpoint=OB, unit="raw")
    cite(93, "S8d", "retention at unequal and similar lengths", ratio["a_recovery"], ratio["b_recovery"])


def main(path):
    ledger = Ledger(path)
    for section in (comparisons, searches, attribution, transfer, speed, coverage):
        section(ledger)
    ledger.verify(path)


if __name__ == "__main__":
    main(Path(sys.argv[1]))
