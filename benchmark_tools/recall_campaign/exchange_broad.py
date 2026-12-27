"""R915. Whole-block exchange on the already exposed 50/51-taxon inputs."""
from collections import defaultdict
import os
import sys

import numpy as np

from common import HERE, REC, WORKING, digest, labels, read, read_groups, task_cpus, timed, write
import copy_outcomes as original
import dense_pairs as scorer
import family_exchange as rules
from report import table
from validation_register import records


def product(path, ref, ids, shared, policy, filters):
    pairs_file = path/WORKING/original.driver.CANDIDATES
    if digest(pairs_file) != digest(shared/policy/WORKING/original.driver.CANDIDATES):
        raise ValueError("Candidate membership changed")
    groups, calls, _ = scorer.parser.infer(path, ref[0], "recovery", "phy")
    expected, = records("R793_scores", policy=policy, scope="full", **filters)
    scorer.compare(scorer.statistics(groups, calls, ref), expected)
    n = len(ids)
    candidate = labels(read_groups(pairs_file, ids), n)
    members = labels([[ids[x] for x in g] for g in groups], n)
    native = np.sort(np.fromiter((ids[a]*n+ids[b] for a, b in calls), dtype=np.int64))
    return rules.Product(candidate, members, native), calls


def decode(groups, pairs, names):
    sets = defaultdict(list)
    for i, group in enumerate(groups):
        sets[int(group)].append(names[i])
    calls = {tuple(names[k] for k in divmod(int(v), len(names))) for v in pairs}
    if len(calls) != len(pairs):
        raise ValueError("Repeated synthetic calls")
    return list(sets.values()), calls


def extra(calls, prior, reference, initial, result):
    change = original.movement(reference[1], prior, calls)
    nt, nf = change["added_tp"], change["added_fp"]
    if change["lost_tp"] or change["removed_fp"] or nt+nf != len(calls) - len(prior):
        raise ValueError("Not a monotone substitution")
    return dict(**change, marginal_precision=nt/(nt+nf) if nt+nf else None,
                **{"delta_"+k:result[k]-float(initial[k]) for k in ("precision", "recall", "f1")})


def study(i, shared):
    checked = original.branch.checked
    tag = "p" + str(i)
    start, proof = checked("R704", tag)
    replay, second = checked("R792", tag)
    regen, source = checked("R751", tag)
    seed = scorer.panel.SEEDS[i]
    if (source["seed"] != seed or second["stamp"] != original.driver.fingerprint()
            or second["source"] != digest(start/"verified.json")
            or second["ref"] != digest(shared/"verified.json")):
        raise ValueError("Wrong history or checkpoint")
    for n in (50, 51):
        case = f"dense{n}_{seed}"
        filters = dict(seed=str(seed), taxa=str(n), mode="phy", arm="recovery")
        reference = scorer.reference(regen/"raw", seed, n)
        names = sorted(reference[0])
        ids = {gene:k for k, gene in enumerate(names)}
        species = np.unique([reference[0][x] for x in names], return_inverse=True)[1].reshape(-1)
        if len(set(species)) != n:
            raise ValueError("Taxon count changed")
        before = start/case/"recovery_phy"
        after = replay/case/"no_large"/"recovery_phy"
        prior = read(before/"audit.json")
        if (digest(before/"audit.json") != proof["proofs"][case]["recovery_phy"]["audit"]
                or digest(before/"out"/original.std.PAIRS) != prior["outputs"][original.std.PAIRS.name]):
            raise ValueError("Expected original pairs")
        ablation, = records("R792_attempts", policy="no_large", **filters)
        original.std.validate(after/"out", ablation)
        a, old = product(before/"out", reference, ids, shared/case, "observed", filters)
        b, _ = product(after/"out", reference, ids, shared/case, "no_large", filters)
        baseline, = records("R793_scores", scope="full", policy="observed", **filters)
        for grain, rule, groups, pairs, stats in rules.route(a, b, species):
            key = dict(seed=seed, taxa=n, grain=grain, rule=rule)
            partition, calls = decode(groups, pairs, names)
            result = scorer.statistics(partition, calls, reference)
            changes = extra(calls, old, reference, baseline, result)
            yield dict(**key, **stats), dict(**key, **result, **changes)


def run(name):
    tag = name.split("-")[1]
    if tag != "all" or task_cpus() != 1 or digest(HERE/"FAMILY_EXCHANGE.md") != rules.LOCK:
        raise ValueError("Changed design")
    dest = REC/"results"/name
    dest.mkdir()
    shared, _ = original.branch.checked("R786", "all")
    audit, scores, clock = [], [], {}
    for i in range(8):
        with timed(clock, f"history{i}"):
            for note, row in study(i, shared):
                audit.append(note)
                scores.append(row)
    if len(scores) != 96:
        raise ValueError("Incomplete history panel")
    table(dest/"audit.tsv", audit)
    table(dest/"scores.tsv", scores)
    write(dest/"verified.json", dict(dataset=tag, job=os.environ["SLURM_JOB_ID"],
          script=digest(__file__), lock=rules.LOCK, routing=digest(rules.__file__), clock=clock,
          files={p.name:digest(p) for p in dest.glob("*.tsv")}))


if __name__ == "__main__":
    run(*sys.argv[1:])
