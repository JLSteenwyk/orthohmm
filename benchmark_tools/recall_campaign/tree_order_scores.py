"""R971. Independently read back every R970 comparison, including remaining changes."""
import os
import shutil
import sys
from unittest.mock import patch

from Bio.SeqIO.FastaIO import SimpleFastaParser

from common import digest, read, task_cpus, write
from endpoint_tables import keyed
from report import table
import tie_scores as older
import tree_order_runs as trials
from validation_register import records


runs, test = trials.runs, trials.test
FIELDS = ("case", "kind", "arm")


def topology_changes(before, after, targets):
    if set(before) != set(after) or not targets.keys() <= after.keys():
        raise ValueError("Changed reconciliation roster")
    for family, original in before.items():
        trial = after[family]
        if trial["input"] != original["input"] or trial["token"] != original["token"]:
            raise ValueError("Changed inputs before row intervention")
        observed = test.canonical(trial["tree"])
        if observed != targets.get(family, test.canonical(original["tree"])):
            raise ValueError("New tree disagrees with factorial")


def confirm_rows(path, order, tag, mapping, before, after, grid, kind, opposite):
    if (digest(path/"orders.json") != tag["orders"] or read(path/"orders.json") != order
            or digest(path/"applied.json") != tag["applied"]):
        raise ValueError("Unverified order plan")
    applied = read(path/"applied.json")
    if (sorted(applied.values()) != sorted(order)
            or sorted(applied) != sorted(p.name for p in (path/"presented").iterdir())):
        raise ValueError("Missing alignment or different presentation")
    checks = {}
    for filename, requested in applied.items():
        sequence = [mapping[x] for x in requested]
        family = test.canonical(sorted(sequence))
        original = before[family]
        if family in checks or sequence == [r[0] for r in original["input"]]:
            raise ValueError("Duplicate or unchanged order")
        with (path/"presented"/filename).open() as f:
            actual = [(original["token"][k], seq) for k, seq in SimpleFastaParser(f)]
        if ([g for g, _ in actual] != sequence or dict(actual) != dict(original["input"])):
            raise ValueError("Changed aligned sequence")
        wanted = grid[tag["case"], tag["arm"], family, opposite, kind]
        if test.canonical(original["tree"]) != grid[tag["case"],tag["arm"],family,kind,kind]["topology"]:
            raise ValueError("Different baseline tree")
        checks[family] = wanted["topology"]
    topology_changes(before, after, checks)
    return dict(targets=len(checks), target_trees=test.canonical(sorted(checks.items())))


def old(folder, entry, ref, key, archived):
    attempts, tags, scores = archived
    trial = attempts[key]
    entry_attempt = {k:v for k, v in trial.items() if k != "dataset"}
    row, info, calls = older.one(folder, entry_attempt, entry, ref, tags[key[:-1]+("sham",)])
    for current, source in ((row, scores[key]), (info, tags[key])):
        if any(str(v) != source[k] for k, v in current.items()):
            raise ValueError("Mismatch to archived R897")
    return calls


def compare_sets(current, previous, original, other, truth):
    """Account for all pair differences, independent of true-positive counts."""
    output = {}
    for label, prior in (("previous", previous), ("own", original), ("other", other)):
        for name, pairs in (("added", current-prior), ("lost", prior-current)):
            output[label+"_"+name+"_tp"] = len(pairs & truth)
            output[label+"_"+name+"_fp"] = len(pairs - truth)
    return dict(**output, **older.compare(current, previous, other))


def cell(folder, entry, opposite_row, tag, orders, archived, grid):
    case, kind, arm = (tag[k] for k in FIELDS)
    code = trials.CODES[arm]
    if tag["switch"] != code or tag["mode"] != "phy":
        raise ValueError("Different earlier interventions")
    path = runs.path(folder, entry, "phy", arm)
    source, owners, remap = runs.rep.audit(entry, runs.BASE, runs.INPUTS)
    normal = runs.rep.load(runs.rep.source(entry, runs.BASE))
    mapping = runs.rep.mapping(normal, "genes")["genes"]
    plan = trials.tie.plan(mapping, kind, "phy", arm, code)
    attempt = {k:v for k, v in tag.items() if k not in (*older.PIN, "orders", "applied", "dataset")}
    with patch.object(runs.src, "command", trials.program):
        if not older.score.attempt(path, attempt, source, entry):
            raise ValueError("Failed CLI trial")
    intervention = older.exposure(path, tag, attempt, plan)
    out = path/"out"
    raw = runs.src.products(out, "phy", arm)
    groups, calls, _ = runs.rep.pairs.infer(out, owners, arm, "phy")
    art, back, mapped = older.score.keyed.recover(out, "phy", remap, owners, groups, calls)
    sample = (case, kind, arm)
    partner = (case, opposite_row["kind"], arm)
    other_kind = partner[1]
    previous = archived[1][(*sample, code)]
    fixed = ("hits", "edges", "candidates", "guide", "aligned")
    if (any(art[k] != previous[k] for k in fixed)
            or any(str(intervention[k]) != previous[k]
                   for k in ("trees", "reps", "exchangeable", "old_queries", "new_queries"))):
        raise ValueError("Changed upstream product")
    original = runs.BASE/("R896-"+previous["dataset"])
    genes = {v:k for k, v in remap["genes"].items()}
    baseline = runs.path(original/code, entry, "phy", arm)/"out"
    before = test.compare(baseline, remap, previous)
    after = test.compare(out, remap, {**art, "trees":intervention["trees"]})
    proof = confirm_rows(path, orders[case][arm][kind], tag, genes, before, after, grid, kind, other_kind)
    ref = runs.rep.pairs.labels(runs.rep.root(entry, runs.BASE), entry)
    summary = runs.rep.pairs.score(mapped, back, ref)
    if summary["calls"] != art["calls"]:
        raise ValueError("Different call digest")
    prior, own, other = (old(original, row, ref, k, archived) for row, k in
                         ((entry, (*sample, code)), (entry, (*sample, "sham")),
                          (opposite_row, (*partner, "sham"))))
    contrasts = compare_sets(mapped, prior, own, other, ref[1])
    evidence = dict(**art, **proof, **intervention, raw=raw["scientific_files"])
    return summary, evidence, contrasts


def run(label):
    if task_cpus() != 1 or shutil.disk_usage(runs.BASE).free < runs.MIN_FREE:
        raise ValueError("Resources")
    entries, orders, design = trials.inputs()
    job, stamp = trials.checked("R970")
    if (job["driver"] != trials.signature() or job["design"] != design
            or job["installation"] != digest(runs.stock.APP/"verified.json")):
        raise ValueError("Unmatched executable or design")
    parent = runs.BASE/"R970-all"
    rows = records("R970_attempts")
    if [{k:v for k, v in r.items() if k != "dataset"} for r in rows] != list(runs.src_file(parent/"attempts.tsv")):
        raise ValueError("Different roster")
    cases = keyed(rows, *FIELDS)
    archived = [keyed(records(k, mode="phy"), *FIELDS, "switch")
                for k in ("R896_attempts", "R897_artifacts", "R897_scores")]
    grid = keyed(records("R969_grid"), "case", "arm", "family", "order", "tokens")
    scores, artifacts, deltas = [], [], []
    folder = runs.BASE/label
    folder.mkdir()
    for (case, kind), entry in sorted(entries.items()):
        opposite = next(k for k in test.KINDS if k != kind)
        for arm in test.ARMS:
            trial = cases.pop((case, kind, arm))
            summary, proof, contrasts = cell(parent, entry, entries[case, opposite], trial, orders, archived, grid)
            key = dict(case=case, kind=kind, arm=arm)
            scores.append(dict(**key, **summary))
            artifacts.append(dict(**key, **proof))
            deltas.append(dict(**key, **contrasts))
    if cases or len(scores) != 12 or job["driver"] != trials.signature():
        raise ValueError("Wrong cohort")
    for name, rows in (("scores", scores), ("artifacts", artifacts), ("contrasts", deltas)):
        table(folder/(name+".tsv"), rows)
    write(folder/"verified.json", dict(dataset="all", job=os.environ["SLURM_JOB_ID"], script=digest(__file__),
          roster=stamp, files={p.name:digest(p) for p in folder.iterdir()}))


if __name__ == "__main__":
    run(sys.argv[1])
