"""R966. Vary the queries only; recover the original scientific outputs first."""
import os
import shutil
import sys

import numpy as np

import median_requests as design
import median_search
from common import REC, digest, task_cpus, timed, write
from endpoint_audit import coverage, labelled, mixture, negative_counts
from reference import Dataset, contains
from report import table
from score_stress import model, projection, shared_counts
from validation_register import records


def confirm(ds, stamp, work):
    _, ticket, receipt = design.source.verified("R965", ds)
    item, = records("R965_evidence", dataset=ds)
    if (ticket["design"] != stamp or ticket["script"] != digest(median_search.__file__)
            or ticket["check"] != digest(design.__file__)
            or ticket["search"] != digest(design.source.mt.__file__)
            or int(item["queries"]) != work[1]["added"]
            or int(item["novel"]) != work[1]["novel"]-work[0]["novel"]):
        raise ValueError("Missing or inconsistent R965 validation")
    return receipt


def membership(genes, pairs, before, sp):
    prior = before["groups"]
    old = model.group_stats(prior, sp)
    now = coverage(genes, sp, pairs)
    shared = shared_counts(prior, genes, sp)
    if pairs is not None:
        original = before["keys"]
        common = int(contains(original, pairs).sum())
        n = len(original)
    else:
        n, common = old["cross_pairs"], shared["cross_pairs"]
    if now["pairs_outside_final_groups"]:
        raise ValueError("Call outside group")
    return dict(**now, members_added=now["all_pairs"]-shared["all_pairs"],
                members_lost=old["all_pairs"]-shared["all_pairs"],
                calls_added=now["predicted_cross_species_pairs"]-common, calls_lost=n-common,
                partition=model.signature(genes),
                native=model.signature(pairs) if pairs is not None else "NA")


def evaluate(d, rule, mode, genes, keys, anchor, labels, prior):
    pairs = keys if mode == "phy" else None
    cov = membership(genes, pairs, anchor, d.sp)
    if rule == "original" and (not np.array_equal(genes, anchor["groups"])
                               or not np.array_equal(keys, anchor["keys"])):
        raise ValueError("Changed R135 control")
    scores, units = [], []
    for ref in d.refs:
        old = prior[ref.name]
        actual = outcome(ref, mode, genes, keys)
        header = dict(rule=rule, mode=mode, endpoint=ref.name)
        mapping, kind = labels[ref.name]
        if rule == "original":
            expected, = records("R530_scores", mode=mode, mask="15", endpoint=ref.name)
            if (cov["partition"] != expected["groups_hash"] or cov["native"] != expected["pair_hash"]
                    or cov["predicted_cross_species_pairs"] != int(expected["native"])
                    or any(float(expected[k]) != actual.summary[k]
                           for k in ("precision", "recall", "f1", "tp", "fp", "fn"))):
                raise ValueError("Different R530 outputs")
        scores.append(dict(**header, **actual.summary, **actual.change(old),
                           **negative_counts(ref, len(actual.fp)), reference_type=kind,
                           **mixture(genes, mapping)))
        weights = np.ones(1) if ref.name == "VGNC" else ref.weights
        for i, (a, b, w) in enumerate(zip(old.counts, actual.counts, weights, strict=True)):
            units.append(dict(**header, index=i, weight=w, old_tp=a[0], old_fp=a[1], old_fn=a[2],
                              tp=b[0], fp=b[1], fn=b[2]))
    return cov, scores, units


def outcome(ref, mode, groups, keys):
    if mode == "phy" and ref.qfo:
        return model.Outcome(ref, pairs=keys)
    return model.Outcome(ref, groups=groups)


def run(label):
    if task_cpus() != 1 or shutil.disk_usage(REC).free < 200*2**30:
        raise ValueError("Resources")
    ds = label.split("-")[1]
    design.validate()
    dest = REC/"results"/label
    dest.mkdir()
    costs, coverage_rows, scores, units = {}, [], [], []
    with timed(costs, "inputs"):
        d = Dataset(ds)
        setup = model.controls(d)
        lengths = np.load(design.source.artifact("R003", ds, "trace.npz"))["lengths"].astype(np.int32)
        selected, _, evidence, work, searches = design.trial(d, setup[1], lengths)
        stamp = design.require(ds, work)
        receipt = confirm(ds, stamp, work)
        rooted = model.root(d, setup[2], setup[3], "equal")
        primary = model.get_hits(d)
        anchor = {key: model.cache(d, "R135", key) for key in ("seq", "phy")}
        labels = {r.name: labelled(r) for r in d.refs}
        prior = {key: {r.name: outcome(r, key, a["groups"], a["keys"]) for r in d.refs}
                 for key, a in anchor.items()}
    for rule in design.RULES:
        with timed(costs, rule):
            use = selected[rule][evidence[0]]
            hits = tuple(v[use] for v in evidence)
            lead = model.rec.evidence.leaders(d.sp, primary, hits)
            for mode in ("seq", "phy"):
                print(ds, rule, mode, len(hits[0]), flush=True)
                genes, keys, stage = projection(d, setup, lengths, rooted, lead, mode)
                cov, rows, counts = evaluate(d, rule, mode, genes, keys, anchor[mode], labels, prior[mode])
                coverage_rows.append(dict(rule=rule, mode=mode, novel=len(hits[0]), **cov, **stage))
                scores.extend(rows)
                units.extend(counts)
            del lead
    for key, rows in (("coverage", coverage_rows), ("scores", scores), ("units", units)):
        table(dest/(key+".tsv"), rows)
    design.validate()
    write(dest/"verified.json", dict(dataset=ds, job=os.environ["SLURM_JOB_ID"], script=digest(__file__),
          clock=costs, design=stamp, evidence=receipt, searches=searches,
          files={p.name: digest(p) for p in dest.iterdir()}))


if __name__ == "__main__":
    run(sys.argv[1])
