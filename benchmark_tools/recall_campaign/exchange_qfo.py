"""R914. Exchange only complete, verified QfO blocks; score after routing."""
import os
import sys

import numpy as np

from common import HERE, REC, WORKING, digest, labels, read_groups, task_cpus, timed, verify, write
import copy_responses as response
import family_exchange as rules
from report import table
from scores import Outcome, group_stats
from validation_register import check, records


def inputs(d, policy):
    _, job = response.protocol.CELLS[policy]
    plan = response.protocol.get(policy)
    raw = response.runner.demand.checked("R789")/policy/WORKING/response.controls.study.src.CANDIDATES
    original, = records("R795_plans", policy=policy)
    if digest(raw) != original["partition"]:
        raise ValueError("Candidate identity mismatch")
    candidate = labels(read_groups(raw, d.ids), d.n)
    groups, pairs, receipt = response.read_phy(d, job, policy, response.runner.__file__)
    audit, = records("R816_audit", policy=policy, stage="full")
    run, = records(job+"_jobs", dataset="qfo")
    if (receipt != audit["after"] or receipt != run["sha256"] or plan["policy"] != policy
            or response.signature(pairs) != audit["sha"] or len(pairs) != int(audit["pairs"])):
        raise ValueError("Not the original verified pair inventory")
    for ref in d.refs:
        parent, = records("R816_scores", policy=policy, stage="full", endpoint=ref.name)
        result = Outcome(ref, pairs=pairs)
        for field in response.controls.PANEL:
            check(parent[field], result.summary[field], field)
    return rules.Product(candidate, groups, pairs)


def scope(result):
    r = result.ref
    true = set(map(int, r.keys[result.tp]))
    if r.name == "VGNC":
        false = {i*r.n+j for i, j in result.fp}
    else:
        false = {int(r.keys[i]) for i in result.fp}
    if true & false:
        raise ValueError("Contradictory calls in one reference")
    return true | false


def design(groups, pairs, sp):
    counts = group_stats(groups, sp)
    counts["largest_group"] = counts.pop("largest")
    present = np.zeros(len(groups), bool)
    present[pairs//len(groups)] = True
    present[pairs%len(groups)] = True
    return dict(**counts, genes=len(sp), calls=len(pairs), coverage=float(present.mean()),
                singleton_fraction=counts["singletons"]/len(sp))


def score(d, a, b):
    baseline = {r.name:Outcome(r, pairs=a.pairs) for r in d.refs}
    prior = design(a.groups, a.pairs, d.sp)
    audit, scores, units = [], [], []
    for grain, rule, groups, pairs, note in rules.route(a, b, d.sp):
        header = dict(grain=grain, rule=rule)
        final = design(groups, pairs, d.sp)
        if (final["groups"] > prior["groups"] or final["singletons"] > prior["singletons"]
                or prior["calls"]+note["added"] != len(pairs)):
            raise ValueError("Membership or addition mismatch")
        audit.append(dict(**header, **note, **final, **{"old_"+k:v for k, v in prior.items()}))
        for r in d.refs:
            first = baseline[r.name]
            result = Outcome(r, pairs=pairs)
            changes = result.change(first)
            previous, current = scope(first), scope(result)
            unknown = note["added"] - len(current - previous)
            if (unknown < 0 or not previous <= current or changes["lost_tp"]
                    or changes["removed_fp"]):
                raise ValueError("Unexplained transition")
            scores.append(dict(**header, endpoint=r.name, **result.summary, **changes,
                               unscored=len(pairs)-len(current), added_unscored=unknown,
                               added_scored_keys=len(current-previous)))
            if r.name == "SwissTrees":
                units.extend(dict(**header, unit=i, tp=int(t), fp=int(f), fn=int(m))
                             for i, (t, f, m) in enumerate(result.counts))
    return dict(audit=audit, scores=scores, units=units)


def run(name):
    tag = name.split("-")[1]
    pins = verify()
    if (tag != "qfo" or task_cpus() != 1 or digest(HERE/"FAMILY_EXCHANGE.md") != rules.LOCK
            or {r["context"] for r in records("R817_effects", scope="within")}
            != set(response.protocol.CELLS)):
        raise ValueError("Expected R913 followed by complete R817")
    dest = REC/"results"/name
    dest.mkdir()
    clock = {}
    with timed(clock, "inputs"):
        d = response.dataset("qfo")
        a, b = [inputs(d, k) for k in ("observed", "no_large")]
    with timed(clock, "exchange"):
        for key, data in score(d, a, b).items():
            table(dest/(key+".tsv"), data)
    write(dest/"verified.json", dict(dataset=tag, job=os.environ["SLURM_JOB_ID"], pins=pins,
          script=digest(__file__), lock=rules.LOCK, routing=digest(rules.__file__), clock=clock,
          files={p.name:digest(p) for p in dest.glob("*.tsv")}))


if __name__ == "__main__":
    run(*sys.argv[1:])
