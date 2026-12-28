"""Assemble publication data from the frozen comparison and the independent readbacks."""
from collections import Counter
from csv import DictReader, DictWriter
from dataclasses import dataclass
from datetime import datetime
from hashlib import sha256
import io
import math
from pathlib import Path
import re
import sys
from zipfile import ZipFile, ZipInfo, ZIP_DEFLATED

import xlsxwriter

ROOT = Path(__file__).resolve().parents[2]
CAMP = ROOT / "benchmark_tools/recall_campaign"
EARLY = ROOT / "manuscript/orthohmm2_nar_20261220"
LEGACY = (ROOT / "manuscript/hmm_frontier_20261201_supplemental_timing"
          / "figure_style_review_20261201")
PRF = {"precision", "recall", "f1"}
TITLE = "OrthoHMM2: HMM-centered orthology inference"
BOOK = "Supplementary_Tables"
NOTES = (
    "One worksheet per table or lettered part. Table numbers link to data. "
    "The TSV archive preserves source precision; NA means unavailable or not applicable.",
    "Rates and differences of rates are fractions. Multiply differences by 100 for percentage points. "
    "Limits are descriptive, not tests of equivalence. Raw pair counts need not reproduce weighted rates.",
    "Control: canonical high-sensitivity OrthoHMM2 (e5c44d89). Recovery: same settings with "
    "--family_recovery (967f2b39). Neither label means the unmodified command-line defaults.",
    "Seq uses groups; Phy includes gene and species trees. The Phy comparison uses native pairs on QfO, "
    "not all pairs in the root groups. Group benchmarks use membership. Do not pool these endpoints.",
    "ob: OrthoBench; qfo: Quest for Orthologs; three: Three Kingdoms; ygob: Yeast Gene Order Browser. "
    "TP, FP and FN refer to true positives, false positives and false negatives, respectively.",
)


def require(condition, context):
    if not condition:
        raise ValueError(context)


def read(name):
    folder = LEGACY if name == "generation_repeats" else EARLY if name.startswith("Table_") else CAMP
    path = folder / (name + ".tsv")
    with path.open(encoding="utf-8", newline="") as f:
        reader = DictReader(f, delimiter="\t")
        data = list(reader)
    require(data and all(None not in r and None not in r.values() for r in data), path)
    require(len(reader.fieldnames) == len(data[0]), ("duplicate column", path))
    return data


def indexed(data, keys):
    result = {tuple(r[k] for k in keys.split()): r for r in data}
    require(len(result) == len(data), ("duplicate key", keys))
    return result


def select(row, columns):
    return {k: row[k] for k in columns.split()}


def tsv(data):
    buf = io.StringIO(newline="")
    w = DictWriter(buf, list(data[0]), delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(data)
    return buf.getvalue().encode("utf-8")


@dataclass(frozen=True)
class Panel:
    number: str
    title: str
    note: str
    sources: str
    data: list
    keys: int = 2


def timings():
    old = indexed(read("Table_S1"), "proteomes method block")
    rows = []
    costs = "wall_s cpu_s task_memory_peak_bytes peak_anon_bytes peak_rss_bytes"
    load = "utilization other_busy_cores busy_siblings"
    stages = "search_s profile_expansion_s clustering_s phylogeny_s missing_taxon_search_s family_recovery_s"
    names = {"new": "OrthoHMM2", "of": "OrthoFinder"}
    for study, source in [("earlier", "R178b_controls"), ("later", "R179_records")]:
        for r in read(source):
            size, block = r["size"], r["block"]
            if study == "earlier":
                method, mode = r["method"].split("-")
                label = names[method] + "-" + mode.title()
                state = "off" if method == "new" else "NA"
                archived = old.pop((size, label, block))
                for k in ("wall_s", "cpu_s", "peak_anon_bytes", "other_busy_cores", "busy_siblings"):
                    require(float(r[k]) == float(archived[k]), ("timing", k, r["job"]))
                times = {k: archived.get(k) or "NA" for k in stages.split()}
            else:
                label = "OrthoHMM2-" + r["mode"].title()
                state = {"control": "off", "candidate": "on"}[r["arm"]]
                require(r["recovery"] == str(state == "on"), ("recovery", r["job"]))
                times = select(r, stages)
            rows.append(dict(window=study, proteomes=size, configuration=label, recovery=state,
                             block=block, **select(r, costs), **select(r, load), **times,
                             **select(r, "genes job samples_sha256")))
    require(not old and len(indexed(rows, "job")) == 72, "timing job inventory")
    indexed(rows, "window proteomes configuration recovery block")
    require(Counter(r["block"] for r in rows) == {k: 12 for k in "123ABC"}, "timing blocks")
    require(Counter(r["proteomes"] for r in rows) == {k: 24 for k in ("4", "8", "12")}, "sizes")
    return rows


def aggregates():
    rows = read("R493_methods")
    by_key = indexed(rows, "panel configuration")
    for r in read("Table_S4"):
        old = by_key["historical", r["configuration"]]
        for k, v in r.items():
            if v != old[k]:
                require(abs(float(v) - float(old[k])) < 5e-11, ("historical", k))
    result = []
    for panel in ("recovery", "control", "historical"):
        group = sorted((r for r in rows if r["panel"] == panel), key=lambda r: -float(r["mean_F1"]))
        require(len(group) == 10, panel)
        for r in group:
            lead = select(r, "panel configuration mean_F1 mean_rank primary_mean_F1 dataset_balanced_F1 "
                             "primary_joint_frontier frontier_count higher_than_OF_Phy")
            result.append({**lead, **r})
    return result


def functional():
    raw = indexed(read("R734_scores"), "configuration metric")
    overlap = indexed(read("R735_overlap"), "configuration metric")
    require(raw.keys() == overlap.keys(), "scored populations")
    rows = []
    for k, r in raw.items():
        ref = overlap[k]
        require(r["shared"] == ref["shared"] and r["changed"] == ref["changed"] == "0", k)
        require(int(r["scored"]) == int(ref["other_n"]) + int(ref["shared"]), k)
        rows.append({**select(r, "configuration metric pairs scored score raw_mean shared changed"),
                     **select(ref, "fraction phy_fraction common_mean other_n phy_other_n other_mean "
                                   "phy_other_mean raw_minus_phy"), **select(r, "raw binding")})
    return rows


def tables():
    panels = []

    def add(code, title, note, sources, expected, data=None, keys=2, fields=None):
        if data is None:
            data = read(sources)
        if fields:
            data = [select(r, fields) for r in data]
        require(len(data) == expected, (code, len(data)))
        require(all(list(r) == list(data[0]) for r in data), code)
        panels.append(Panel(code, title, note, sources, data, keys))

    def metrics(source, k="measure"):
        return [r for r in read(source) if r[k] in PRF]

    add("S1", "Matched resource measurements",
        "Earlier: four configurations. Later: two modes with recovery off or on. Compare only within block "
        "and window. Times in seconds; task peak is the memory measure in Figure S7. Other busy cores: mean busy logical CPUs outside the task, out of 192.",
        "R178b_controls Table_S1 R179_records", 72, timings())
    add("S2a", "Earlier computational optimization",
        "Original versus accelerated OrthoHMM2 before family recovery. Differences count unequal scientific files. "
        "These are not trials of the optional method.", "Table_S2", 6)
    add("S2b", "Study products and revision IDs",
        "Canonical controls and recovery, including 4 and 8 proteome subsets. Each row represents one run. "
        "Hashes identify files or manifests, not equivalence between settings.", "R696_products", 24)
    add("S2c", "Original OrthoHMM and OrthoHMM2",
        "Three bacterial proteomes. Original: OrthoHMM1; sensitive and phylogeny: the two OrthoHMM2 modes "
        "without recovery. Times in seconds, 16 physical cores. Not part of the scaling comparisons.",
        "generation_repeats", 9)
    add("S2d", "Proteomes and subset membership",
        "SHA-256 and protein counts refer to prepared FASTA files. ob4 and ob8 mark nested OrthoBench subsets. "
        "For QfO, operation identifies the member of the corrected archive. YGOB needs all three v7 files in S2e.",
        "R1025_inventory", 118, keys=2)
    add("S2e", "Source files for the four biological datasets",
        "Source sizes and hashes before preparation. Versioned match: fixed Ensembl download verified against "
        "the retained file. Historical copy required: the moving UniProt location now gives different bytes (S2f).",
        "R1022_downloads", 28)
    add("S2f", "Check of the moving Three Kingdoms source",
        "A separate download of Xenopus laevis, not the file used for inference. Compare S2d and S2e. "
        "The observed release does not date the study copy. This is not the QfO correction.",
        "R1024_provider", 1)
    add("S3", "OrthoFinder-Phy repeatability",
        "Pairwise comparisons of replicate files. Row order or gene order can differ without changing "
        "the set of pairs. The pair and topology hashes are specific to each size.", "Table_S3", 3)
    add("S4a", "Score, rank and frontier by panel",
        "Read each ten-row panel separately. Competitors are fixed. Historical denotes the earlier order. "
        "Each rank is relative to that panel. Lower ranks are better. Three QfO metrics vote once in the dataset-balanced mean.",
        "R493_methods Table_S4", 30, aggregates())
    add("S4b", "Conditional uncertainty in aggregate differences",
        "Recovery minus comparator. The same OrthoBench, SwissTrees and Three Kingdoms units were resampled "
        "across methods. VGNC and TreeFam-A were fixed. A negative rank change is an improvement.",
        "R695_changes", 72)
    add("S4c", "Aggregate differences after omitting families",
        "Omit up to one or two units per resampled benchmark in S4b. Ranges include no omissions. "
        "Argmin and argmax give example zero-based omissions (R668 units). Counts describe overlapping "
        "choices, not replicates or probabilities. Lower rank is better.",
        "R942_contrasts", 144, keys=3)
    add("S4d", "Endpoint sensitivity to family omissions",
        "Counts of subsets with recovery at least as high as its control. Joint: all five benchmarks at once. "
        "P: precision, R: recall. As in S4c, VGNC and TreeFam-A stay fixed. Three Kingdoms weights half of "
        "each between-family error per family.",
        "R942_protection", 24, keys=3)
    add("S4e", "Joint changes across paired resamples",
        "Same draws as S4b. Counts, not probabilities. Each rate must not fall on any benchmark. "
        "Requirements: precision and F1 preserved, BUSCO precision one, recall up by at least 0.02 "
        "on two benchmarks including a primary one, higher mean F1 and better mean rank. "
        "Both: same draw for both modes.",
        "R1004_joint", 3, fields="configuration draws precision recall f1 busco substantial higher_mean "
                                "better_rank precision_f1 mean_and_rank requirements all_rates requirements_and_recall")
    add("S4f", "Per-benchmark changes across paired resamples",
        "Recovery minus control in S4e. Point: change on all families. Lower, equal and higher count draws. "
        "Low, median, high: percentiles 2.5, 50 and 97.5. No intervals for the two fixed benchmarks.",
        "R1004_rates", 30, keys=3)
    add("S5a", "Pair counts and scores across tools",
        "Independent read of frozen predictions. Endpoint-specific weighting and smoothing were retained. "
        "The YGOB readback here concerns OrthoHMM2 only. The pairs column counts submitted pairs where applicable.",
        "R827_scores", 64,
        fields="endpoint configuration arm tp fp fn precision recall f1 units pairs groups assigned overlap "
               "parser prediction inputs references counts_sha")
    add("S5b", "Coverage, fragmentation and merging",
        "Control and recovery. Co-membership, cross-species closure and reported pair counts need not agree. "
        "Eligible FPR is only defined for enumerated negatives. Split and mixed labels measure fragmentation and merging.",
        "R492_audit", 20,
        fields="endpoint mode arm unit groups singletons largest size_p95 proteins species all_pairs cross_pairs "
               "cross_coverage singleton_gene_fraction singleton_group_fraction predicted_cross_species_pairs "
               "pair_covered_genes pair_gene_fraction pairs_outside_final_groups reference_type reference_labels "
               "split_labels pieces max_pieces touching_groups mixed_label_groups labels_mixed max_labels_per_group "
               "eligible_positives eligible_negatives fnr_raw fpr_raw fpr_eligible")
    add("S5c", "Yeast Gene Order Browser comparison",
        "Archived OrthoFinder v3.1.5 group scores. Full denotes phylogenetic inference. Compare to the four "
        "OrthoHMM2 YGOB rows in S5a. Group memberships rather than native calls were evaluated in both Phy modes.",
        "R158_context", 2, [r for r in read("R158_context") if r["arm"].startswith("orthofinder_")])
    add("S5d", "Identical proteins in development and yeast inputs",
        "Targets: records in development sets. Queries: YGOB genes with an exact amino-acid match, "
        "ignoring case and a terminal stop. Distinct: unique matching sequences. Labeled: genes in scored "
        "pillars. The union counts each yeast gene or pillar once, regardless of the number of targets.",
        "R1013_exact", 4, fields="panel targets matching_targets queries distinct labeled unlabeled pillars")
    add("S5e", "Sensitivity of the yeast similarity screen to the QfO input release",
        "DIAMOND 2.1.11 matches with the archived September input (before) and with corrected QfO (after). "
        "A positive pillar contains at least one matching gene. Includes unscored genes in the gene row only. "
        "This check did not change any prediction.",
        "R1013_changes", 2, fields="unit total before after both gained lost neither")
    add("S5f", "Yeast group scores under alternative scoring masks",
        "Fixed predictions, including within-species pairs. Drop gene or pillar: omit exact matches or their "
        "entire pillars before scoring. Screen strata: retain all genes in pillars with or without a hit in the "
        "corrected screen. Each cross-pillar FP contributes half per endpoint. Singletons lack positive pairs.",
        "R1015_scores", 30, keys=3, fields="scope mode arm pillars genes singletons positive_pairs "
                                            "tp fp fn precision recall f1")
    add("S5g", "Changes to individual yeast pairs with recovery",
        "Control to recovery, as in S5f. Neither: reference pairs absent from both predictions. "
        "Marginal precision: added TP divided by all added calls (NA without additions). "
        "Strata are additive in counts, not in rates.",
        "R1015_changes", 10, fields="scope mode retained_tp retained_fp added_tp added_fp lost_tp removed_fp "
                                     "neither marginal_precision")
    add("S5h", "Paired differences among the yeast group scores",
        "Recovery minus reference (earlier column) in the same mode, in fractions. Low and high: descriptive "
        "2.5th and 97.5th percentiles from paired pillar resampling. The masks overlap and a negative screen "
        "cannot exclude homology. No additional validation set or selection step.",
        "R1016_effects", 60, keys=4, fields="scope mode reference metric pillars earlier recovery delta low high replicates")
    add("S5i", "Exact identity and similarity screen status",
        "Binary flags: exact sequence match, hit before and after correcting QfO. Gene rows count YGOB genes. "
        "Pillar rows classify the whole pillar if any member matched. Truth: reference pair count, "
        "only applicable to pillar rows. A negative screen does not establish absence of a homolog.",
        "R1014_classes", 16, keys=4, fields="unit exact historical corrected pillars labeled unlabeled truth")
    add("S5j", "Whole yeast pairs by type of pillar",
        "Each pair appears once. Positive: at least one gene in the pillar had a screen hit. "
        "One and many: single or multiple reference genes, not inferred family size. "
        "Drop pillar excludes entire pillars with exact matches. Full retains them. Counts are not summed across masks.",
        "R1027_pairs", 40, keys=3, fields="scope mode first second retained_tp retained_fp added_tp added_fp "
                                        "lost_tp removed_fp")
    add("S5k", "Errors involving singletons or pillars without a hit",
        "Distinct pairs from S5j. TP and FP: whole counts. Remaining columns describe only FP. "
        "Crossing: one positive and one negative pillar. Touching: at least one endpoint. "
        "The two touching counts may overlap. Singleton refers to reference membership.",
        "R1028_burden", 12, keys=3)
    add("S5l", "Precision within the two yeast screen strata",
        "Share: fraction of scored predictions, allocating half of an error to each endpoint pillar. "
        "Truth: reference pairs. Within: midpoint share times precision change. Composition: midpoint "
        "precision times share change. The two terms sum across strata to the change in S5m.",
        "R1028_strata", 8, keys=3)
    add("S5m", "Pooled changes in yeast precision",
        "Control and recovery: fractions of scored predictions in agreement with the reference. "
        "Within and composition sum the respective terms in S5l. Delta: recovery minus control. "
        "This post hoc partition describes the observed change and does not attribute causality.",
        "R1028_precision", 4)
    add("S6a", "What changed with family recovery",
        "Recovery minus control, both modes. Paired 95% limits use the stated units. Added PPV uses OrthoBench "
        "weights there and raw counts elsewhere. Keep development, transfer, post-lock and stress series separate.",
        "R902_contrasts", 54, keys=3)
    add("S6b", "Family-level contrasts and simultaneous intervals",
        "100,000 paired draws per endpoint. Both marginal and adjusted limits are given; the latter cover 48 contrasts "
        "within each endpoint. No comparable family resampling for VGNC or pooled TreeFam-A.",
        "R759_intervals", 192)
    add("S6c", "Influence of individual OrthoBench families",
        "Delete one family and recompute the two Phy scores and ranks. Full and omitted differences are OrthoHMM2 "
        "minus OrthoFinder. Uncertainty in family definition is not included.", "R733_omissions", 140)
    add("S6d", "Recovery versus each competing configuration",
        "Recovery minus the other configuration. Paired marginal 95% intervals, 20,000 family resamples. "
        "These are not the 100,000 draws or the simultaneous intervals in the expansion analysis in S6b.",
        "R669_deltas", 144)
    add("S6e", "TRAF4 and FTCD family examples",
        "Peer denotes OrthoFinder-Phy. Parts gives the number of reference proteins in each intersecting group. "
        "Extra genes count off-reference members, not necessarily paralogs. Scores use group membership.",
        "R732_examples", 6, keys=3)
    add("S6f", "How many additional errors would reverse each gain?",
        "Sensitivity only. Replace one newly added true pair with a false pair in the same unit, keeping labels "
        "and total calls fixed. Most and least damaging first for the named rate, not F1. One gives the rate "
        "after one such replacement. NA: no strict loss even at the last possible replacement.",
        "R974_margins", 40, keys=4)
    add("S7a", "Conditional functional scores and common pairs",
        "For each tool and metric, compare with recovery OrthoHMM2-Phy. Fraction refers to the named tool; "
        "phy_fraction to this reference. FAS draws are separate. Unscored pairs are not negative pairs.",
        "R734_scores R735_overlap", 30, functional())
    add("S7b", "Change of scored population",
        "Recovery minus control. The GO and EC differences arise from which pairs were scored. FAS subsets are "
        "unmatched. The scored fractions are not estimates of overall sensitivity.", "R721_functional", 6)
    add("S7c", "QfO proteins with predicted orthologs",
        "Covered proteins have at least one cross-species partner. Sum over proteomes and divide by the summed "
        "number of proteins once per method. This denominator does not depend on functional annotation.",
        "R734_species", 780)
    add("S8a", "Evidence through the pipeline",
        "Each transition uses its named predecessor. Counts are unweighted. Direct evidence and shared "
        "membership need not persist. Precision does not apply to a search or graph support count.",
        "R649_stages", 165)
    add("S8b", "Origins of missed relationships",
        "Classify each control Phy miss once by the latest available support. Counts of recovered pairs exclude "
        "new losses of previously correct predictions. These categories do not identify causes.", "R644c_origins", 55)
    add("S8c", "Search evidence for added QfO pairs",
        "Complement: joins of families with disjoint species. Island: isolated copies. Native medium: tree calls. "
        "Support denotes a direct significant hit in either direction. Do not add across overlapping benchmarks.",
        "R777_pairs", 27)
    add("S8d", "Pair retention by ratio of protein lengths",
        "A: shorter to longer length ratio below 0.5. B: at least 0.8. Raw: all cross-species reference pairs. "
        "Species or label: units represented in both strata. Peer is OrthoFinder-Phy. Gaps are A minus B.",
        "R738_contrasts", 14, [r for r in read("R738_contrasts") if r["stratum"] == "length_ratio_lt0.5"],
        fields="endpoint stratum reference unit matched a_n b_n a_control b_control control_gap "
               "a_recovery b_recovery recovery_gap a_peer b_peer peer_gap")
    add("S9a", "Family expansion and recovery",
        "Seq, provisional candidate closure, original and expanded Phy, and the two recovery modes. "
        "Expanded closure is not a reconciled result. Only the designated Phy arms use gene trees.",
        "R662_cells", 36, fields="endpoint cell unit precision recall f1 tp fp fn groups singletons "
                                "predicted_cross_species_pairs pair_gene_fraction")
    add("S9b", "Expansion and inferred species tree",
        "Expanded minus original. The root filter, mean family and guide effects over both orders, and satellite "
        "detachment sum to the total. No individual effect is an estimate of species tree correctness.",
        "R757_effects", 36)
    add("S9c", "Factorial evaluation of the recovery modules",
        "H: supplementary HMM search. C: complementary groups. I: isolated copies. S: reciprocal core split "
        "(Seq). M: alternative root (Phy). The primary HMM search is present in every cell.",
        "R530_scores", 160, fields="endpoint mode mask modules precision recall f1 tp fp fn groups singletons "
                                 "native added_tp added_fp lost_tp removed_fp marginal_precision")
    add("S9d", "Incremental module contributions",
        "Mean contribution over the 24 module orders within each mode. First and last give the two extreme "
        "backgrounds. Module labels follow S9c. The five-way row averages the five development endpoints.",
        "R531_attribution", 144, metrics("R531_attribution"))
    add("S9e", "Markers used to infer the species tree",
        "Original and expanded candidate families. Markers are single-copy families. Counts per taxon include "
        "placement markers. A shared exact marker contains the same genes before and after expansion.",
        "R761_support", 8)
    add("S9f", "Species tree agreement by marker coverage",
        "Minimum: markers per species required in both trees. Prune once per comparison, without re-estimating "
        "the trees. Split: unrooted bipartition. Clade: rooted cluster. Shared and per tree use the retained "
        "taxa only.", "R761_splits", 24)
    add("S9g", "Species tree comparisons by marker coverage",
        "Minimum coverage of the taxa in each pair across both guides. Turnover counts changed predictions and "
        "gain is signed. Positive counts include pairs ineligible for cross-species calls. Raw recall differences "
        "are not official weighted or smoothed rates.", "R763_balance", 80, keys=3)
    add("S9h", "Which Phy pairs shared a gene tree?",
        "For high-confidence calls, compare single-copy candidates with tree-based speciations. Without "
        "tree: single-copy pairs plus joins between candidates. QfO rows repeat predictions for each "
        "reference. Simulation counts are pooled within condition, not averages of replicate scores.",
        "R1020_shares", 24, keys=4)
    add("S9i", "Pair counts by evidence in OrthoHMM2-Phy",
        "Speciation and conflict: high and medium confidence in one tree. Single copy: one per species, "
        "no gene tree. Complement and island: joins of intact families and of isolated copies. Do not "
        "count unlabelled pairs as negatives or combine QfO references.",
        "R1020_routes", 120, keys=4)
    add("S10a", "Locked simulated histories",
        "Each input has two modes and three arms: original (canonical control), recovery and OrthoFinder. "
        "Final has ten seeds in seven conditions. Additional large has five other seeds in two conditions.",
        "R716b_counts", 480, fields="phase seed condition mode arm tp fp fn predicted_pairs precision recall "
                                   "f1 coverage groups singletons fragmented merged calls")
    add("S10b", "Simulations against OrthoFinder v3.1.5",
        "Matched mode, OrthoHMM2 minus OrthoFinder. For all conditions, average within seed first. The deletion "
        "limits give the range on omitting one seed. Positive and negative cases count individual inputs.",
        "R654_contrasts", 132, metrics("R654_contrasts", "metric"))
    add("S10c", "Matching the initial homology searches",
        "Earlier study, not a recovery test. HMM E < 0.0001. Cutoff applies to DIAMOND only. "
        "Difference here is DIAMOND minus HMM mean family recall. Chosen: 1 at the selected cutoff. "
        "Hits include cross-species paralogs.",
        "R904_grid", 16, fields="split cutoff chosen datasets homology_denominator hmm_recall "
                               "diamond_recall difference hmm_homolog_hits diamond_homolog_hits "
                               "hmm_nonhomolog_hits diamond_nonhomolog_hits")
    add("S10d", "Ortholog pairs after the matched graph procedure",
        "Reporting cases only. Hits are directed homology matches. Positives and TP, FP and FN are "
        "unordered ortholog pairs after clustering. Common: called by both arms. No family recovery.",
        "R904_counts", 70, keys=3, fields="condition seed arm genes homology_recall homolog_hits "
                                        "nonhomolog_hits positives tp fp fn common_tp common_fp")
    add("S10e", "HMM versus DIAMOND in earlier simulations",
        "HMM minus DIAMOND. Five seed differences, 95% paired seed limits and, for F1, limits adjusted "
        "across eight contrasts. Homology recall is the search diagnostic. Precision, recall and F1 "
        "describe ortholog pairs.",
        "R905_effects", 32)
    add("S10f", "Discordant ortholog pairs after clustering",
        "Pairs unique to each arm. Sum deltas separately within each axis to recover S10e. Counts pooled; "
        "effects averaged. Direct: hit support. Path: shared edges, shared hits, arm-specific hits, other or "
        "none. Other_path: connected in the other graph.",
        "R905_contributions", 88, keys=3)
    add("S11a", "Nested taxon sampling",
        "Eight histories. Each taxon count is a nested input. Shared48 restricts assessment to the unchanged species. "
        "OF: OrthoFinder. Step contrasts compare adjacent samples. Boundary: central step minus mean of adjacent steps.",
        "R707_effects", 360, metrics("R707_effects"))
    add("S11b", "Large-copy refinement ablation",
        "No_large disables only the large-copy split. Compare with observed in the same mode, arm, size and scope. "
        "This is a diagnostic test on exposed cases, not the published method.", "R794_effects", 168,
        metrics("R794_effects"))
    add("S11c", "Sources of changes in nested simulations",
        "Phy calls added or removed by recovery. Shared48 scores the original 48 species. Primary columns "
        "count the directions with a significant direct hit in the first search. Do not sum totals and parts.",
        "R707_support", 80, keys=3)
    add("S11d", "Copy splitting in QfO: delivered predictions",
        "Phy with the original policy (observed), one split disabled (no_medium or no_large) or both "
        "disabled (neither). Base and full: without or with family recovery. Native pairs, not co-membership. "
        "Only observed is in the main comparison.",
        "R816_scores", 24, [r for r in read("R816_scores") if r["stage"] in ("base","full")], keys=3)
    add("S11e", "Label changes upon recovery within each copy policy",
        "Full minus base in S11d. Added and lost true and false calls are counted before averaging. "
        "Marginal precision uses only the added calls. No bootstrap of individual pairs.",
        "R816_changes", 12, [r for r in read("R816_changes") if (r["prior"],r["stage"])==("base","full")])
    add("S11f", "Effects of disabling the copy splits",
        "Context: S11d stages or their difference (recovery). Named policies minus observed. Medium and large: "
        "average over the other split. Interaction: neither minus both one-split removals plus observed. "
        "Intervals use 18 paired SwissTrees families.",
        "R817_effects", 162, [r for r in read("R817_effects") if r["scope"]=="across"
                              and r["context"] in ("base","full","recovery")], keys=3)
    add("S11g", "Effects of family and species tree changes in QfO",
        "Large split off minus on, before recovery. Medium split active or inactive. Change families and "
        "species tree (guide) in both orders and average. Their sum equals total. Interaction: change in "
        "the family effect after changing guide.",
        "R825_effects", 72, [r for r in read("R825_effects") if r["medium"] in ("active","inactive")
                             and r["contrast"] in ("family","guide","total","interaction")], keys=3)
    add("S11h", "Which original joins were already present after changing the split rules?",
        "Original joins: pairs added between families with both split rules in place. New joins: analogous "
        "pairs under the indicated policy. Original in base: already called without recovery. Full comprises "
        "root (no joins) and extra (between families). Unrestricted includes unassessed pairs.",
        "R816_overlap", 28, keys=3, fields="policy endpoint label original_joins new_joins original_in_base "
                                          "original_in_root original_in_extra original_in_full")
    add("S12a", "Repeatability and input representation",
        "Off and on, original four CPUs (matched), one CPU, reversed records, renamed genes and renamed files "
        "(taxa). The calls column counts changed pair sets after restoring labels. These are not new histories.",
        "R784_overview", 40)
    add("S12b", "Effects under each representation",
        "Recovery minus control at identical representation. dP, dR and dF are precision, recall and F1 changes "
        "in fractional units. The paired seed intervals do not treat repeated labels as independent.",
        "R784_effects", 110)
    add("S12c", "Sensitivity to a unit change in secondary scores",
        "Gate: integer shift at admission. Shift: score change before ranking for novel hits. No other change. "
        "Cross counts use Seq cross-species closure or Phy native pairs. Compare to gate = shift = 0.",
        "R901_counts", 54, keys=3)
    add("S12d", "Separating admission from ranking",
        "Differences from the unchanged score. Joint: both changes. Interaction: joint minus gate-only and "
        "rank-only effects. Unchanged rates need not imply unchanged predictions. Not a precision tolerance.",
        "R901_effects", 120, keys=3)
    add("S12e", "Gene identifier effects at two decision points",
        "R: change tied representatives. T: rename tips only for rooting. RT: both. Relative to original "
        "call differences between names, a switch resolves or induces pair disagreements. Rate deltas: "
        "switch minus its own input control. Each direction is separate.",
        "R898_effects", 20, keys=3)
    add("S12f", "Fixed predictions after taxon omissions",
        "Delete scored rows touching one or two taxa without rerunning inference. Seq, Phy: recovery minus "
        "control. Head to head: Phy with recovery minus OrthoFinder-Phy. Lower and higher count negative "
        "and positive differences. Subsets overlap.",
        "R920_contrasts", 90, keys=3, fields="endpoint omitted comparison metric subsets positive_min "
        "positive_max both_p_f1_lower lower ties higher minimum maximum")
    add("S12g", "Gene tree topology at fixed aligned residues",
        "For every affected family, cross row order with anonymous tip assignments (tokens) from the "
        "original (matched) and gene-renamed (genes) runs. Topology is the digest of unrooted splits "
        "after restoring names. Arms and contrasts repeat the same families.",
        "R969_grid", 32, keys=2, fields="case arm family order tokens topology follows_order follows_tokens")
    add("S12h", "Intervention on row order after the name switches",
        "Targeted histories only. Previous: differences after T (control) or RT (recovery) in S12e. "
        "Resolved and induced refer to distinct pair differences, not to correction of errors. "
        "Opposite: comparator after restoring gene identities.",
        "R972_residuals", 12, keys=3)
    add("S12i", "Scope of the targeted repeats",
        "Each arm and direction is separate. All histories with an unrooted change were retested. Prior, "
        "resolved, induced and remaining count differences in call sets by pair. Untargeted outcomes "
        "refer to S12e, not additional runs.",
        "R972_scope", 8, keys=3)
    add("S12j", "Choosing family representatives near the median length",
        "Original: select up to three. Inclusive: keep cutoff ties. Interior: remove a contested tie. "
        "Opposite: reverse the choice within a tie. All: use the whole eligible family. New and lost "
        "calls are relative to the original within mode and dataset.",
        "R966_coverage", 30, keys=3, fields="dataset mode rule novel groups singletons largest size_p95 "
        "proteins species predicted_cross_species_pairs pair_covered_genes pair_gene_fraction "
        "members_added members_lost calls_added calls_lost")
    add("S12k", "Accuracy by representative choice",
        "Same treatments as S12j. Original = R138. R138, R002 and historical columns give differences "
        "from recovery, the canonical control and the historical control respectively, in fractional units. "
        "Pair counts precede benchmark weighting.",
        "R967_effects", 50, keys=3)
    add("S13a", "Precision requirements in development screens",
        "Initial: higher of historical and canonical controls per endpoint. All also includes recovery. "
        "Keep F1: 1 if every endpoint must meet that F1 threshold. Cost: worst precision shortfall. "
        "Zero: none. Open: unrestricted. Omit limits remove one screen at a time.",
        "R907_summary", 32)
    add("S13b", "Empirical frontiers of recall and F1",
        "For each outcome, minimum precision cost and attained mean at every nondominated point. "
        "Mean R: recall. Tied entries may have identical scores. Definitions as in S13a.",
        "R907_frontiers", 168)
    add("S13c", "Profiles at each nondominated point",
        "Settings on the development frontiers in S13b. These are not independent validation results. "
        "Screen and rule identify the original research record. Rank replaces one mode in the ten-method panel.",
        "R907_leaders", 186)
    add("S14a", "Fresh recovery runs with a later build",
        "f9409c9d vs 967f2b39 at fixed inputs. Each row compares all scientific files, not timings. "
        "File counts include intermediate products. Native pairs: Phy calls. Group pairs: Seq closure. NA: not tabulated. "
        "See S14b for failed runs.",
        "R977_products", 8, keys=3)
    failure = []
    for source in ("R708_checks", "R767_checks"):
        r, = read(source)
        status = "signal " + r["signal"] if "signal" in r else "exit " + r["status"]
        failure.append(dict(dataset=r["dataset"], mode="seq", job=r["failed_job"], status=status,
                            error=r.get("error", "unresolved"),
                            **select(r, "genes hits edges groups wall_s cpu_s peak_rss_bytes oom_kills affinity_violations")))
    add("S14b", "Incomplete inference runs from the same series",
        "Both attempts stopped before final output. Counts describe the earlier search and graph, "
        "not final predictions. Resource use is incomplete and not a timing comparison.",
        "R708_checks R767_checks", 2, failure, keys=3)
    add("S14c", "Replaying only the downstream steps",
        "Separate from S14a. Reused primary hits and, for Phy, raw gene trees. These counts distinguish "
        "reused from newly generated files. Each eligible dataset has both modes. ob4: four proteomes.",
        "R744_inventory", 8, fields="dataset mode job source series source_job genes orthogroups singletons "
        "files archived_fasta_msa local_files reused_raw_trees new_rooted_and_reconciled")
    add("S14d", "Excluded QfO downstream replays",
        "No QfO run qualified for the paired comparison in S14c. Even exact Seq files do not guarantee "
        "matching intermediate counts or a completed Phy run. NA: no comparison recorded.",
        "R744_exclusions", 3)
    add("S14e", "Startup check on four proteomes",
        "Independent Seq blocks. Original: e5c44d89 without recovery. Frozen: 967f2b39 with recovery. "
        "Release: f9409c9d with recovery. Recovery columns sum search for missing taxa and family recovery. "
        "Remaining is a difference, not compilation time. Other busy cores count logical CPUs.",
        "R978_blocks", 9)
    add("S14f", "Within-block ratios for the startup check",
        "Version divided by reference in S14e. A, B, C: paired observations. MAD: median absolute deviation. "
        "Peak memory is for the full task. Do not pool with S1 or compare to OrthoFinder here.",
        "R978_ratios", 9, [r for r in read("R978_ratios") if r["metric"] in
                           {"wall_s", "cpu_s", "task_memory_peak_bytes"}], keys=3)
    window = read("R1009_records")
    add("S15a", "Recovery and OrthoFinder on four proteomes",
        "Separate balanced study, 73,266 proteins, 32 physical cores, 128 GiB. Both OrthoHMM2 modes use recovery. "
        "Task peak includes more than anonymous memory. RSS sums processes. Utilization: CPU time divided by "
        "32 times elapsed time. Busy siblings: load on paired hardware threads. Backups overlapped A3, B4, D2 and D3.",
        "R1009_records", 16, window, keys=3,
        fields="block position configuration run job wall_s cpu_s task_memory_peak_bytes peak_anon_bytes "
        "peak_rss_bytes utilization other_busy_cores busy_siblings")
    add("S15b", "Resource use and concurrent activity",
        "A to D: measured values per block in S15a. MAD: unscaled median absolute deviation. "
        "Other busy cores: mean number of busy logical CPUs outside the task, out of 192. Neither time nor resource use is adjusted for load.",
        "R1011_resources", 32)
    add("S15c", "Paired ratios, OrthoFinder to OrthoHMM2",
        "One ratio per block. Above one: the OrthoHMM2 value was lower. "
        "Median and MAD summarize ratios, not marginal times. Use only for the four-proteome input in S15a.",
        "R1011_ratios", 15, keys=3)
    direct = indexed(window, "run job")
    steps = []
    for r in read("R1009_stages"):
        m = direct[r["run"], r["job"]]
        steps.append(dict(**select(m, "block position configuration job"), **select(r, "definition stage seconds")))
    add("S15d", "Stage durations and cumulative timestamps",
        "OrthoHMM2: elapsed seconds per stage. OrthoFinder: cumulative timestamps at whole-second precision "
        "from its start message, not stage durations. Use S15a for the entire command.",
        "R1009_records R1009_stages", 132, steps, keys=3)
    add("S15e", "Output agreement across the four blocks",
        "A to D: counts or SHA-256 digests. Distinct: number of values across the blocks. Matching: blocks equal "
        "to the same treatment in S1 (block A or 1). OrthoFinder pairs and tree: raw files. Pair set and rooted topology: "
        "independent of output order. MCL: initial clustering.",
        "R1011_outputs", 36, keys=2)
    add("S15f", "OrthoFinder-Phy family files relative to block A",
        "Records sorted by identifier within files. Unequal: files with different records; unequal ungapped: "
        "after deleting gaps. Missing and new count file names. Sequences_ids: family inputs. Alignments_ids: "
        "aligned families, not restricted to the species tree.",
        "R1047_families", 8, fields="block stage source_job files missing new unequal unequal_ungapped canonical_sha256")
    lengths = indexed(read("R1047_branches"), "block branch")
    species = []
    for r in read("R1047_species"):
        item = select(r,"block source_job columns removed added alignment patterns tree")
        for j in range(1,7):
            entry = lengths[r["block"],str(j)]
            require(entry["source_job"]==r["source_job"],"tree job")
            item["edge_"+str(j)] = entry["length"]
        species.append(item)
    add("S15g", "OrthoFinder-Phy species alignments and branch lengths",
        "Columns in the species alignment. Removed and added count site patterns with multiplicity versus block A, "
        "ignoring order. Edges in clade order: C. elegans, D. melanogaster, other three taxa excluding C. elegans, "
        "G. gallus, Gallus plus Rattus, R. norvegicus. Digests are SHA-256.",
        "R1047_species R1047_branches", 4, species)
    local = [r for r in read("R1033_panels") if r["source"]=="local"]
    add("S16a", "Eligibility for gene-level scoring on OrthoBench",
        "Disjoint predictions from S5a. Overlap counts genes in more than one prediction; reference overlap counts "
        "such genes among the 1,895 labelled proteins. Broccoli remained in the pair analysis only.",
        "R1033_panels", 12, local, fields="configuration arm groups assigned singletons overlap reference_overlap reason")
    add("S16b", "Gene and pair measures on the same groups",
        "Retain or omit reported singletons. Precision and recall refer to genes unless marked pair. "
        "Self and assignment credits add to pair recall to give gene recall. Fusion and fission refer to reference families.",
        "R1034_scores", 22, keys=3, fields="configuration arm singletons precision recall pair_precision "
        "pair_recall pair_f1 self_credit assignment_credit missing_groups missing_genes fusion fission entropy")
    add("S16c", "Changes with recovery on OrthoBench",
        "Recovery minus control. Paired 95% intervals from 20,000 draws of 70 reference families. "
        "Positive, negative and tied: numbers of draws. Leave min and max: omitting one family at a time.",
        "R1041_intervals", 16, keys=3)
    add("S16d", "Contributions to the precision change",
        "Native singletons retained. Each anchor is one reference gene. Hit and out: direction of change in "
        "reference and outside members of its group. Via true and via false sum to the change in pair precision.",
        "R1040_components", 18, [r for r in read("R1040_components") if r["singletons"]=="retain"],
        keys=3, fields="configuration hit_direction out_direction anchors purity_gained purity_lost "
        "old_singletons new_singletons via_true via_false pair_precision pair_recall precision recall")
    families = indexed(read("R1041_scope"), "configuration")
    tests = []
    for r in read("R1041_signs"):
        counts = families[r["configuration"],]
        tests.append(dict(**r, **{"families_"+k: counts[k] if r["singletons"]=="retain" else "NA"
                                 for k in ("lost","gained","more_reference","more_outside","fewer_outside")}))
    add("S16e", "Opposite changes in gene and pair precision",
        "Numbers of paired samples or omissions by sign. Families lost or gained: number containing at least "
        "one gene with a loss or gain of purity. Family counts describe the original assignments, not resampled data.",
        "R1041_signs R1041_scope", 8, tests, keys=3)
    trials = []
    publication = indexed(read("R1037_panels"), "configuration")
    values = indexed(read("R1034_article"), "configuration species_in_size apply_mask metric")
    for r in read("R1035_references"):
        name = r["configuration"]
        row = values[name,r["species_in_size"],r["apply_mask"],"precision"]
        trials.append(dict(**r, **select(publication[name,],"species groups joins"),
                           precision_change=str(float(row["difference"])/100)))
    add("S16f", "Readback of the three published OrthoFinder3 sheets",
        "Not local runs. Species in size: species counted in each group. Mask 1: omit uncertain members. "
        "Agree: measures matching Table 1.1 of Emms et al. (2026) after rounding. Precision change: calculated minus published, as a fraction.",
        "R1037_panels R1034_article R1035_references", 12, trials, keys=3)
    require(len(set(p.number for p in panels)) == len(panels), "duplicate worksheet")
    return panels


def cell(value):
    # Preserve identifiers and checksums, even if a digest happens to be all digits.
    if len(value) < 32 and re.fullmatch(r"-?(?:0|[1-9]\d*)(?:\.\d+)?(?:e[+-]?\d+)?", value, re.I):
        return float(value) if "." in value or "e" in value.lower() else int(value)
    return value


def workbook(panels):
    dest = io.BytesIO()
    with xlsxwriter.Workbook(dest, {"in_memory": True, "strings_to_urls": False,
                                   "strings_to_formulas": False}) as book:
        book.set_properties(dict(title=TITLE, author="Jacob L. Steenwyk",
                                 created=datetime(2026, 12, 27)))
        navy, teal, ink = "#1D3641", "#007064", "#172F39"

        def style(**values):
            return book.add_format(dict(font_name="Arial", font_size=10, font_color=ink,
                                        valign="vcenter") | values)
        top = style(bold=True, font_size=14, font_color="#FFFFFF", bg_color=navy, indent=1)
        header = style(bold=True, font_color="#FFFFFF", bg_color=teal, indent=1, text_wrap=True)
        link = style(bold=True, font_color=teal, underline=True, align="center", bg_color="#DEF0E9")
        info = style(text_wrap=True, indent=1, bg_color="#EDF4F4")
        formats = []
        for bg in ("#FFFFFF", "#F0F5F7"):
            formats.append(dict(
                label=style(text_wrap=True, indent=1, bg_color=bg),
                integer=style(num_format="0", bg_color=bg, indent=1),
                real=style(num_format="0.0000000", bg_color=bg, indent=1),
                small=style(num_format="0.0000E+00", bg_color=bg, indent=1),
                na=style(font_color="#5E6A6E", align="center", bg_color=bg),
            ))
        index = book.add_worksheet("Guide")
        index.hide_gridlines(2)
        index.set_zoom(85)
        for j, width in enumerate([13, 38, 10, 84, 34]):
            index.set_column(j, j, width)
        index.set_row(0, 35)
        index.merge_range(0, 0, 0, 4, TITLE + "   |   Supplementary tables", top)
        for i, note in enumerate(NOTES, 1):
            index.set_row(i, 33)
            index.merge_range(i, 0, i, 4, note, info)
        key = len(NOTES) + 1
        index.set_row(key, 26)
        index.write_row(key, 0, ["Table", "Title", "Rows", "Interpretation", "Sources (TSV)"], header)
        index.freeze_panes(key + 1, 1)
        index.set_landscape()
        index.fit_to_pages(1, 0)
        index.repeat_rows(0, key)
        for i, p in enumerate(panels, key + 1):
            index.set_row(i, 64)
            index.write_url(i, 0, "internal:" + p.number + "!A1", link, p.number)
            index.write_row(i, 1, [p.title, len(p.data), p.note, p.sources], formats[i % 2]["label"])
            ws = book.add_worksheet(p.number)
            ws.hide_gridlines(2)
            ws.set_zoom(85)
            ws.set_tab_color(teal if int(re.search(r"\d+", p.number).group()) % 2 else navy)
            ws.set_landscape()
            ws.repeat_rows(0, 2)
            ws.repeat_columns(0, p.keys - 1)
            ws.freeze_panes(3, p.keys)
            ws.write_url(0, 0, "internal:Guide!A1", link, "Guide")
            ws.set_row(0, 34)
            ws.set_row(1, 60)
            ws.set_row(2, 50)
            columns = list(p.data[0])
            span = min(len(columns) - 1, 6)
            ws.merge_range(0, 1, 0, span, p.number + "   |   " + p.title, top)
            ws.merge_range(1, 0, 1, span, p.note, info)
            ws.autofilter(2, 0, len(p.data) + 2, len(columns) - 1)
            widths = {}
            for j, column in enumerate(columns):
                size = max(len(r[column]) for r in p.data)
                label = column.replace("_", " ")
                width = max(18, len(max(label.split(), key=len)) + 6, min(33, size + 4))
                widths[column] = width
                ws.set_column(j, j, width)
                ws.write_string(2, j, label, header)
            for y, row in enumerate(p.data, 3):
                height = 1
                for x, col in enumerate(columns):
                    v = cell(row[col])
                    if isinstance(v, float):
                        kind = "small" if 0 < abs(v) < .00001 else "real"
                    elif isinstance(v, int):
                        kind = "integer"
                    elif v == "NA":
                        kind = "na"
                    else:
                        height = max(height, math.ceil(len(v) / ((widths[col] - 3) * .76)))
                        kind = "label"
                    require(ws.write(y, x, v, formats[(y - 3) % 2][kind]) == 0, (p.number, x, y))
                ws.set_row(y, 16 * height + 5)
    return dest.getvalue()


def archive(panels):
    result = io.BytesIO()
    entries = {"Table_" + p.number + ".tsv": tsv(p.data) for p in panels}
    entries["Guide.tsv"] = tsv([dict(table=p.number, title=p.title, rows=len(p.data),
                                     interpretation=p.note, sources=p.sources) for p in panels])
    entries["README.txt"] = ("\n\n".join((TITLE, *NOTES, "Table_S1 through Table_S4 in the sources "
        "column refer to the earlier manuscript/orthohmm2_nar_20261220 directory. generation_repeats "
        "is in manuscript/hmm_frontier_20261201_supplemental_timing/figure_style_review_20261201. Other sources "
        "refer to benchmark_tools/recall_campaign. All inputs are tab-delimited UTF-8 files.")) + "\n").encode()
    entries["SHA256SUMS"] = "".join(sha256(data).hexdigest() + "  " + name + "\n"
                                     for name, data in entries.items()).encode()
    with ZipFile(result, "w") as z:
        for name, data in entries.items():
            z.writestr(ZipInfo(name), data, compress_type=ZIP_DEFLATED, compresslevel=9)
    return result.getvalue()


if __name__ == "__main__":
    out = Path(sys.argv[1])
    out.mkdir(parents=True, exist_ok=True)
    panels = tables()
    for ext, data in [(".xlsx", workbook(panels)), (".zip", archive(panels))]:
        (out / (BOOK + ext)).write_bytes(data)
        print(BOOK + ext, len(data), sha256(data).hexdigest())
