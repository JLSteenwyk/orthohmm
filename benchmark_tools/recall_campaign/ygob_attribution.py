"""R180. Decompose fixed YGOB transfer results; no training on held-out pillars."""
from collections import Counter, defaultdict
from itertools import combinations
from pathlib import Path
import csv
import os
import numpy as np

from common import ARCHIVE, HERE, REC, PHY, digest, frozen, read, timed, write
from panel import rows
from report import table
from ygob_confirmation import ygob, projected, membership, read_predictions, score_groups, paired_bootstrap
from benchmark_tools.assemble_ygob_validation import read_checkpoint, verify_file


def bound(record):
    path = Path(record["path"])
    verify_file(path, record)
    return path


def comparator(pillars, universe):
    frozen = read(ARCHIVE/"benchmark_tools/results/ygob_frozen_results_20260916.json")
    protocol = read(bound(frozen["admission"]))["native"]
    scores = read(bound(frozen["full_results"]))["scores"]
    if dict(read(bound(protocol["orthofinder_environment"]))["packages"])["orthofinder"] != "3.1.5":
        raise ValueError("Different comparator")
    result = {}
    for name in ("orthofinder_full", "orthofinder_sequence_only"):
        record = protocol["native_groups"][name]
        source = bound(record["native"])
        if record["format"] == "native_mcl_checkpoint":
            groups = read_checkpoint(source, bound(record["sequence_ids"]), universe)
        else:
            groups = read_predictions(source, record["format"])
        computed = score_groups(groups, pillars, universe)
        if (set(membership(groups)) != universe or computed != scores[name] or
                computed["metrics"] != frozen["scores"][name]["metrics"]):
            raise ValueError("Unreproduced OrthoFinder score")
        result[name] = computed
    return result


def contributions(pairs, recovery, pillars):
    """Attribute only pairs that span distinct intact sources of the same recovered root."""
    origins = {}
    for r in recovery:
        for gene in r["genes"].split(","):
            if gene in origins:
                raise ValueError("Ambiguous source")
            origins[gene] = r["recovery_family"], r["source_family"], r["evidence"]
    counts = defaultdict(Counter)
    for a,b in pairs:
        x, u, event = origins[a]
        y, v, other = origins[b]
        if x != y or u == v or event != other:
            raise ValueError("Not a cross-source change")
        counts[event,x]["tp" if pillars[a] == pillars[b] else "fp"] += 1
    return counts


def concentration(counts):
    """Report by source type and across all parents. No reference identifiers exported."""
    for category in ("all", *sorted({e for e, _ in counts})):
        values = [c for (e, _), c in counts.items() if category == "all" or category == e]
        good = sum(r["tp"] for r in values)
        bad = sorted((r["fp"] for r in values), reverse=True)
        total = sum(bad)
        yield dict(channel=category, parents=len(values), tp=good, fp=total,
                   marginal_precision=good/(good+total), with_error=sum(x>0 for x in bad),
                   mixed=sum(c["tp"]>0 and c["fp"]>0 for c in values),
                   error_only=sum(c["tp"]==0 for c in values),
                   worst=bad[0], top5=sum(bad[:5]), top10=sum(bad[:10]),
                   for_half_errors=int(np.searchsorted(np.cumsum(bad),total*.5))+1 if total else 0)


def compare(results, baseline):
    selected = {k:v for k,v in results.items() if k == baseline or k.startswith("recovery")}
    summary = paired_bootstrap(selected, baseline=baseline, replicates=20000, seed=61125)
    for label, metrics in summary["comparisons"].items():
        for metric, r in metrics.items():
            a, b = (selected[k]["metrics"][metric] for k in (baseline, label))
            if abs(b-a-r["difference_percentage_points"]/100) > 1e-14:
                raise ValueError("Bootstrap mismatch")
            yield dict(comparison=baseline, candidate=label, metric=metric,
                       comparator_score=a, score=b, delta=b-a,
                       low=r["paired_95_percent_ci"][0]/100, high=r["paired_95_percent_ci"][1]/100,
                       low_adjusted=r["bonferroni_ci"][0]/100, high_adjusted=r["bonferroni_ci"][1]/100)


def run(dest):
    dest.mkdir()
    clock = {}
    source = REC/"results/R158-ygob"
    with timed(clock, "binding"):
        if any(digest(source/name) != sha for name,sha in read(source/"verified.json")["files"].items()):
            raise ValueError("Source contrast changed")
        _,_,_,_,pillars,universe = ygob.preflight(ARCHIVE)
        results = comparator(pillars, universe)
        for mode in ("seq", "phy"):
            results["recovery_"+mode] = read(source/(mode+"_pillars.json"))["recovery"]
    with timed(clock, "attribute"):
        folder = REC/"confirmation/R140-ygob-phy/out"/PHY
        manifest = read(folder/"provenance_manifest.json")["family_recovery"]
        log = read(source/"phy_verified.json")
        if digest(folder/"orthohmm_recovery.tsv") != read(folder.parents[1]/"validation.json")["recovery_sha256"]:
            raise ValueError("New origin table")
        original = read_predictions(frozen("ygob","phy")/"out"/PHY/ygob.HOGS, "root_hogs")
        treatment = read_predictions(folder/ygob.HOGS, "root_hogs")
        ref = membership(pillars)
        prior, after = (projected(p, ref) for p in (original, treatment))
        if (prior - after or len(after-prior) != log["cross_family_pairs"]
                or log["cross_family_pairs"] != manifest["cross_family_pairs"]):
            raise ValueError("Inexact attribution")
        with (folder/"orthohmm_recovery.tsv").open() as stream:
            counts = contributions(after-prior, csv.DictReader(stream, delimiter="\t"), ref)
        evidence = list(concentration(counts))
        phy, = (r for r in rows(source/"paired.tsv") if r["mode"] == "phy")
        if (any(evidence[0][s] != int(phy["added_"+s]) for s in ("tp","fp"))
                or {r["channel"]:r["parents"] for r in evidence[1:]} != manifest["evidence"]):
            raise ValueError("Incorrect origin accounting")
        table(dest/"concentration.tsv", evidence)
    with timed(clock, "compare"):
        table(dest/"comparisons.tsv", [r for baseline in ("orthofinder_full","orthofinder_sequence_only")
                                      for r in compare(results, baseline)])
    write(dest/"verified.json", dict(dataset="ygob", clock=clock, job=os.environ["SLURM_JOB_ID"],
          script=digest(__file__), source=digest(source/"verified.json"),
          files={p.name:digest(p) for p in dest.iterdir()}))


if __name__ == "__main__":
    run(REC/"results/R180-ygob")
