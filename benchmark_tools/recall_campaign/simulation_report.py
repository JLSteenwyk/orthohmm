"""Audit the native CLI from case inputs to paired seed-level contrasts."""
import argparse
from collections import Counter, defaultdict
import sys

import numpy as np

from common import ARCHIVE, BUILD, REC, HERE, PIN, WORKING, digest, read, verify
from sim_cli import (case_inputs, command_for, identity, load_predictions,
                     score_pairs, sim)
from panel import rows
from report import table
from screen_report import cost

MEASURES = ("precision", "recall", "f1", "coverage")


def checked_groups(path, families, genes):
    groups = [line.split() for line in path.read_text().splitlines()]
    if not all(groups):
        raise ValueError("Empty predicted group")
    def label(groups):
        index = {g: i for i, group in enumerate(groups) for g in group}
        if set(index) != set(genes) or sum(map(len, groups)) != len(index):
            raise ValueError("Bad partition")
        return index
    locus = label(families)
    assignment = label(groups)
    return dict(
        groups=len(groups), singletons=sum(len(g) == 1 for g in groups),
        singleton_fraction=sum(len(g) == 1 for g in groups) / len(genes),
        fragmented=sum(len({assignment[g] for g in family}) > 1 for family in families),
        merged=sum(len({locus[g] for g in group}) > 1 for group in groups),
        n_families=len(families), group_sha256=digest(path),
    )


def pair_set(pairs):
    return {tuple(sorted(p)) for p in pairs}


def audit(base, prepared, mode, build):
    name, truth, records, owners, species = prepared
    d = base/name/mode
    entry = read(base/name/(mode+".json"))
    cmd = command_for("new-"+mode, d, sys.executable, "mafft")
    cmd[cmd.index("-c")+1] = "4"
    if build != BUILD:
        cmd.append("--family_recovery")
    if read(d/"command.json") != dict(cmd=cmd, build=str(build),
                    inputs={r["path"]:r["sha256"] for r in records}):
        raise ValueError("Unexpected simulation command")
    if any(digest(d/"input"/r["path"].split("/")[-1]) != r["sha256"] for r in records):
        raise ValueError("Copied inputs changed")
    if entry["status"] != "complete":
        if (mode != "phy" or sim.failure(1, (d/"native.log").read_text())["reason"]
                != entry["reason"] or entry["status"] != "no_connected_markers"):
            raise ValueError("Unexpected failure")
        return entry, None, {}
    method = sim.METHOD if mode == "phy" else sim.SEQUENCE_METHOD
    pairs, files = load_predictions(method, d/"out", owners, species)
    work = d/"out"/WORKING
    hits = work/"high_sensitivity_checkpoint"
    files += [hits/f"hit_{tag}.npy" for tag in ("queries", "targets", "scores")]
    score = score_pairs(pairs, truth["ortholog_pairs"], owners)
    outputs = {f.name:digest(f) for f in files}
    if read(d/"audit.json") != dict(outputs=outputs, result=score, metrics=digest(d/"metrics.json")):
        raise ValueError("Mismatched outputs")
    for k in (*MEASURES, "predicted_pairs", "tp", "fp", "fn"):
        if entry[k] != score["pair_endpoint_coverage" if k == "coverage" else k]:
            raise ValueError("Mismatched score")
    calls = pair_set(pairs)
    true = pair_set(truth["ortholog_pairs"])
    counts = Counter(owners.values())
    universe = (len(owners)**2-sum(n*n for n in counts.values()))//2
    if (len(calls) != len(pairs) or len(calls & true) != entry["tp"] or
            len(calls - true) != entry["fp"] or len(true - calls) != entry["fn"]):
        raise ValueError("Mismatched pair sets")
    metrics = read(d/"metrics.json")
    stats = checked_groups(work/"orthohmm_edges_clustered.txt",
                           list(truth["families"].values()), owners)
    stats.update(false_positive_rate=entry["fp"]/(universe-len(true)),
                 false_negative_rate=1-entry["recall"],
                 rss_gib=metrics["peak_process_tree_rss_gib"],
                 core_splits=metrics["counts"].get("recovery_core_splits"),
                 output_sha256=outputs[files[0].name])
    return entry, calls, stats


def gather(stage, label, manifest, receipt=None):
    build = REC/read(receipt)["build"] if receipt else BUILD
    snapshot = identity(build)
    if receipt and (snapshot != read(receipt)["files"] or
            (stage in ("final", "additional_large") and read(receipt)["status"] != "frozen")):
        raise ValueError("Unexpected candidate build")
    if stage == "dev":
        cases = sim.cases(ARCHIVE)
        paths = [REC/f"results/{label}{suffix}-dev" for suffix in ("", "b")]
        expected = {0, 63}
    else:
        if not manifest or digest(REC/f"simulation/{stage}/verified.json") != manifest:
            raise ValueError("Manifest checksum")
        cases = read(REC/f"simulation/{stage}/verified.json")["datasets"]
        paths = sorted((REC/"results").glob(label+"p[0-9]*-"+stage))
        expected = set(range(len(cases)))
        lo, hi = PIN[stage+"_seeds"]
        if (set(row["seed"] for row in cases) != set(range(lo,hi+1)) or
                len(cases) != (2 if stage == "additional_large" else 7)*(hi-lo+1)):
            raise ValueError("Seed set mismatch")
    outputs, jobs = {}, []
    observed = set()
    for path in paths:
        v = read(path/"verified.json")
        meta = read(path/"inputs.json")
        jobs.append(dict(run=path.name, dataset=stage, **cost(path/"verified.json")))
        if (v["stage"] != stage or meta["stage"] != stage or meta["build"] != snapshot or
                meta["job"] != v["job"] or len(meta["cpus"]) != 4 or
                any(digest(path/k) != v["files"][k] for k in ("inputs.json", "scores.tsv"))):
            raise ValueError("Unverified run")
        selected = cases[meta["start"]:meta["end"]]
        if (len(selected) != v["count"] or meta["cases"] !=
                [[r["condition"], r["seed"], r["truth_sha256"]] for r in selected]):
            raise ValueError("Case identity")
        observed.update([meta["start"]] if stage == "dev" else range(meta["start"], meta["end"]))
        report = list(rows(path/"scores.tsv"))
        if len(report) != 2*len(selected):
            raise ValueError("Score count")
        for row in selected:
            prepared = case_inputs(row, stage)
            for mode in ("seq", "phy"):
                record, calls, stats = audit(path, prepared, mode, build)
                key = row["condition"], row["seed"], mode
                if key in outputs or key != (record["condition"], record["seed"], record["mode"]):
                    raise ValueError("Repeated or mismatched cases")
                serialized = {k:"NA" if value is None else str(value) for k,value in record.items()}
                if report.pop(0) != serialized:
                    raise ValueError("Summary differed from native score")
                outputs[key] = (dict(record, **stats, truth_sha256=row["truth_sha256"]),
                                calls, pair_set(prepared[1]["ortholog_pairs"]))
    if observed != expected:
        raise ValueError("Missing cases")
    table(HERE/f"{label}_jobs.tsv",jobs)
    table(HERE/f"{label}_scores.tsv",[outputs[k][0] for k in sorted(outputs)])
    return outputs


def replay_match(data):
    accepted = {"seq":"R069:margin_similar","phy":"R069:either_matched"}
    replay = {(r["condition"],int(r["seed"]),r["mode"]):r
              for r in rows(REC/"results/R082b-dev/scores.tsv")
              if r["experiment"] == accepted[r["mode"]]}
    complete = 0
    for key, (r, calls, _) in data.items():
        if calls is None:
            if key in replay:
                raise ValueError("Unexpected failure")
            continue
        if any(r[tag] != int(replay[key][tag]) for tag in ("tp","fp","fn")):
            raise ValueError("Count difference on development panel")
        complete += 1
    print("Matched",complete,"of",len(data),"attempts, remaining are matched marker failures")


def paired(baseline, candidate):
    if set(baseline) != set(candidate):
        raise ValueError("Different cases")
    for key in sorted(candidate):
        origin, prior, truth = baseline[key]
        current, calls, check = candidate[key]
        if truth != check or origin["truth_sha256"] != current["truth_sha256"]:
            raise ValueError("Different references")
        result = dict(condition=key[0], seed=key[1], mode=key[2],
                      control=origin["status"], candidate=current["status"],
                      failure_zero_d_f1=(current["f1"] or 0)-(origin["f1"] or 0))
        if prior is not None and calls is not None:
            gain, loss = calls-prior, prior-calls
            result.update(added_tp=len(gain & truth), added_fp=len(gain-truth),
                          removed_tp=len(loss & truth), removed_fp=len(loss-truth),
                          added_precision=len(gain & truth)/len(gain) if gain else None)
            for k in (*MEASURES,"fragmented","merged","singletons","groups","tp","fp","fn"):
                result["control_"+k] = origin[k]
                result["candidate_"+k] = current[k]
                result["d_"+k] = current[k]-origin[k]
        yield result


def summarize(records):
    groups = defaultdict(list)
    for r in records:
        groups[r["condition"],r["mode"]].append(r)
    for (condition,mode),all_rows in sorted(groups.items()):
        paired_rows = [r for r in all_rows if "d_f1" in r]
        n = len(paired_rows)
        out = dict(condition=condition,mode=mode,n_attempts=len(all_rows),paired=n,
                   control_failures=sum(r["control"]!="complete" for r in all_rows),
                   candidate_failures=sum(r["candidate"]!="complete" for r in all_rows),
                   failure_zero_d_f1=np.mean([r["failure_zero_d_f1"] for r in all_rows]))
        if n:
            indices = np.random.default_rng(61125).integers(n,size=(20000,n))
            for k in MEASURES:
                d = np.array([r["d_"+k] for r in paired_rows])
                for arm in ("control_","candidate_"):
                    out[arm+k] = np.mean([r[arm+k] for r in paired_rows])
                out["d_"+k] = d.mean()
                bounds = np.quantile(d[indices].mean(axis=1),[.025,.975]) if n>1 else (None,None)
                out["lo_"+k],out["hi_"+k] = bounds
                out["negative_"+k] = int(np.count_nonzero(d < 0))
            for k in ("added_tp","added_fp","removed_tp","removed_fp"):
                out[k] = sum(r[k] for r in paired_rows)
            added = out["added_tp"]+out["added_fp"]
            out["added_precision"] = out["added_tp"]/added if added else None
            out["condition_f1_gate"] = out["d_f1"] >= -.005
        yield out


def main():
    p = argparse.ArgumentParser()
    p.add_argument("stage",choices=("dev","validation","recheck","final","additional_large"))
    p.add_argument("label")
    p.add_argument("receipt")
    p.add_argument("--baseline")
    p.add_argument("--sha")
    args = p.parse_args()
    verify()
    candidate = gather(args.stage,args.label,args.sha,REC/args.receipt)
    if args.stage == "dev":
        replay_match(candidate)
        return
    if not args.baseline:
        raise ValueError("Provide frozen control")
    baseline = gather(args.stage,args.baseline,args.sha)
    contrast = list(paired(baseline, candidate))
    summary = list(summarize(contrast))
    table(HERE/f"{args.label}_paired.tsv", contrast)
    table(HERE/f"{args.label}_conditions.tsv", summary)
    for r in summary:
        print(r["mode"],r["condition"],r["paired"],r["control_failures"],r["candidate_failures"],
              *(round(r["d_"+k],6) if r["paired"] else None for k in MEASURES))


if __name__ == "__main__":
    main()
