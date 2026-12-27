"""R793. Independent readback for the single locked R791 ablation."""
import os
import sys

import numpy as np

import branch_rescue as branch
import copy_native as driver
from common import REC, WORKING, digest, read, task_cpus, timed, write
import dense_pairs as scorer
from dense_readback import verify
from endpoint_tables import keyed
from panel import rows
from report import table
import standalone_check as std
from validation_register import records


BASE = REC / "results"
MEASURES = ("genes", "positives", "tp", "fp", "fn", "tn", "calls", "precision", "recall", "f1",
            "fnr", "fpr", "coverage", "groups", "singletons", "singleton_fraction", "n_families",
            "empty_founders", "fragmented", "merged", "pair_digest", "attempt_recall", "attempt_f1")
LEVELS = ("outside", "lost", "new", "joint")


def clades(path, tips, original=False):
    from Bio import Phylo

    tree = Phylo.read(path, "newick")
    names = [tip.name for tip in tree.get_terminals()]
    if (len(names) != len(set(names)) or not tips.issubset(names)
            or (not original and len(names) != len(tips))):
        raise ValueError("Mismatched species guide")
    # Restrict all descendant sets to the sampled tips. Collapse unary branches.
    nodes = {frozenset(t.name for t in node.get_terminals()) & tips for node in tree.get_nonterminals()}
    return {part for part in nodes if 1 < len(part) < len(tips)}


def guide(folder, truth, tips):
    count = read(folder / "metrics.json")["counts"]
    if (count["phylogeny_species_tree_checkpoint_hit"] or count["phylogeny_checkpoint_hits"]
            or count["phylogeny_remapped_checkpoint_hits"]):
        raise ValueError("Trees were not rebuilt")
    phy = folder / "out"
    path = phy / std.TREE
    sizes = [len(row.split()) for row in (phy / WORKING / driver.CANDIDATES).read_text().splitlines()]
    if len(sizes) != count["phylogeny_candidate_families"] or not min(sizes):
        raise ValueError("Candidate counts differ")
    found = clades(path, tips)
    return dict(candidates=len(sizes), maximum=max(sizes), tips=len(tips), guide=digest(path),
                trees=count["phylogeny_reconciled_families"], markers=count["phylogeny_species_tree_families"],
                reference=len(truth), clades=len(found), matching=len(found & truth)), found


def movement(truth, before, after):
    return dict(retained_tp=len(before & after & truth), retained_fp=len((before & after) - truth),
                added_tp=len((after - before) & truth), added_fp=len((after - before) - truth),
                lost_tp=len((before - after) & truth), removed_fp=len((before - after) - truth))


def distribution(fixed, positive, before, after, old, bit):
    """Rebuild the original arm marginal without treating all negative non-calls as known."""
    ledger = list(branch.observe(fixed, positive, before, after))
    for part, label in ((k, v) for k in range(4) for v in ("positive", "negative")):
        selected = {r["native"]:r["n"] for r in ledger if r["partition"] == part and r["label"] == label}
        prior = [r for r in old if int(r["partition"]) == part and r["label"] == label]
        if (len(prior) != 4 or sum(int(r["n"]) for r in prior if int(r["native"]) & bit)
                != selected[1] + selected[3] or ((label == "positive" or part)
                and sum(int(r["n"]) for r in prior) != sum(selected.values()))):
            raise ValueError("Not the R788b comparison")
        yield dict(label=label, eligibility=LEVELS[part], before=selected[1]+selected[3],
                   after=selected[2]+selected[3], lost=selected[1], gained=selected[2], retained=selected[3])


def fixed_regions(ref, case, mode, order, anchor):
    fields = []
    for policy in ("observed", "no_large"):
        root = ref / case / policy
        product = root / ("refined.txt" if mode == "seq" else WORKING + "/" + driver.CANDIDATES)
        fields.append(branch.co_membership(product, order, anchor[0]))
    return fields


def outcome(status, groups, calls, ref):
    if status == "complete":
        result = scorer.statistics(groups, calls, ref)
        if result.keys() != set(MEASURES):
            raise ValueError(("Unexpected metric", result.keys() ^ set(MEASURES)))
        return result
    if status != "no_eligible_markers":
        raise ValueError("Unrecognized failure")
    return {**dict.fromkeys(MEASURES), "genes":len(ref[0]), "positives":len(ref[1]),
            "attempt_recall":0., "attempt_f1":0.}


def study(code, i):
    tag = f"p{i}"
    src = BASE / f"{code}-{tag}"
    raw, proof = branch.checked("R704", tag)
    regen, data = branch.checked("R751", tag)
    ref, _ = branch.checked("R786", "all")
    meta = verify(BASE, src.name)
    if (meta["stamp"] != driver.fingerprint() or meta["source"] != digest(raw/"verified.json")
            or meta["ref"] != digest(ref/"verified.json")):
        raise ValueError("Altered inputs")
    seed = scorer.panel.SEEDS[i]
    if data["seed"] != seed:
        raise ValueError("Wrong seed")
    trials = keyed(list(rows(src/"attempts.tsv")), "taxa", "policy", "arm", "mode")
    if len(trials) != len(list(driver.schedule(i))):
        raise ValueError("Missing attempt")
    anchor = scorer.reference(regen/"raw", seed, 48)
    order = {g:j for j,g in enumerate(sorted(anchor[0]))}
    pos = branch.subset(order, anchor[1])
    scores, changes, channels, trees = [], [], [], []
    for n in (50, 51):
        full = scorer.reference(regen/"raw", seed, n)
        if not anchor[0].items() <= full[0].items() or not np.array_equal(pos, branch.subset(order, full[1])):
            raise ValueError("Different common set")
        tips = set(full[0].values())
        target = clades(regen/"raw"/str(seed)/"species.nwk", tips, True)
        if len(target) != n-2:
            raise ValueError("Reference is not rooted binary")
        case = f"dense{n}_{seed}"
        for mode in std.MODES:
            fixed = fixed_regions(ref, case, mode, order, anchor)
            old = records("R788b_bins", seed=str(seed), taxa=str(n), mode=mode)
            for index, arm in enumerate(std.ARMS):
                key = arm + "_" + mode
                before, after = raw/case/key, src/case/"no_large"/key
                run = trials[str(n), "no_large", arm, mode]
                status = run["status"]
                if (run["status_sha"] != digest(after/"status.json") or run["log"] != digest(after/"native.log")
                        or run["seed"] != str(seed) or status != read(after/"status.json")["status"]
                        or digest(before/"audit.json") != proof["proofs"][case][key]["audit"]):
                    raise ValueError("Changed receipt")
                base = dict(seed=seed, taxa=n, mode=mode, arm=arm)
                original = None
                guides = []
                for policy, folder, state in (("observed", before, "complete"), ("no_large", after, status)):
                    groups = pairs = None
                    if state == "complete":
                        groups, pairs, sha = scorer.parser.infer(folder/"out", full[0], arm, mode)
                        if policy == "observed":
                            field = std.PAIRS if mode == "phy" else std.GROUPS
                            if read(folder/"audit.json")["outputs"][field.name] != sha:
                                raise ValueError("Original native SHA mismatch")
                            original = pairs
                        else:
                            final = std.products(folder/"out", mode, arm)
                            if (any(str(v) != run[k] for k,v in final.items())
                                    or run["metrics"] != digest(folder/"metrics.json")
                                    or run["args_sha"] != digest(folder/"replay.json")):
                                raise ValueError("Ablation inventory mismatch")
                        if mode == "phy":
                            guides.append(guide(folder, target, tips))
                    for scope, sample in (("full", full), ("shared48", anchor)):
                        metrics = outcome(state, groups, pairs, sample)
                        scores.append(dict(**base, policy=policy, scope=scope, status=state, **metrics))
                        if policy == "no_large" and state == "complete":
                            def subset(calls):
                                return {(a,b) for a,b in calls if a in sample[0] and b in sample[0]}
                            moves = movement(sample[1], subset(original), subset(pairs))
                            changes.append(dict(**base, scope=scope, **moves))
                if status != "complete":
                    continue
                region = distribution(fixed, pos, branch.subset(order, original),
                                      branch.subset(order, pairs), old, 1 << index)
                channels.extend(dict(**base, **r) for r in region)
                if mode == "phy":
                    (a, x), (b, y) = guides
                    for policy, record in (("observed", a), ("no_large", b)):
                        trees.append(dict(**base, policy=policy, shared_clades=len(x & y), **record))
    return dict(scores=scores, changes=changes, channels=channels, trees=trees)


def run(name, code):
    tag = name.split("-")[1]
    i = int(tag[1:])
    if task_cpus() != 1 or not (0 <= i < 8 and tag == f"p{i}"):
        raise ValueError("Use one CPU for one history")
    dest = BASE / name
    dest.mkdir()
    clock = {}
    with timed(clock, tag):
        data = study(code, i)
    files = {}
    for key, values in data.items():
        path = dest/(key + ".tsv")
        table(path, values)
        files[path.name] = digest(path)
    write(dest/"verified.json", dict(job=os.environ["SLURM_JOB_ID"], dataset=tag, files=files,
         script=digest(__file__), checkpoint=driver.fingerprint(), clock=clock,
         parent=digest(BASE/(code+"-"+tag)/"verified.json")))


if __name__ == "__main__":
    run(*sys.argv[1:])
