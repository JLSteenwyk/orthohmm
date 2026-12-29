"""J051. Seal complete direction-constrained decisions for each D/U input."""
import argparse

import numpy as np

from common import task_cpus, timed
from joint_evidence import base, code, finish, sources, verify
from report import table
import lineage_rules as rules
import structure_audit as diagnostic
from structure_audit import ex, study, cases, replay
from scope_project import gate


def paths(root, mode):
    return [*diagnostic.paths(root, mode), root/f"J050-{mode}"]


def driver():
    return {**diagnostic.driver(), **code(__file__, rules)}


def spec(root, mode):
    return dict(mode=mode, base=ex.lock.decision(root, mode), reference=replay.decision(root, mode),
                decisions=rules.policies(mode))


def audit(root, mode):
    path = root/f"J051-{mode}"
    proof = verify(path)
    if (proof["driver"] != driver() or proof["settings"] != spec(root, mode)
            or proof["source"] != sources(paths(root, mode))):
        raise ValueError("Directional evidence changed")
    return path


def emit(root, dest, d, folders, meta):
    plan = meta["base"]
    blocks, scores, original, ev = ex.ballot(d, folders, plan)
    ex.original(root, d, plan, original)
    p = ex.project.method_scores(scores, plan["method"], len(d.called))
    gain = gate.gains(d, blocks, original, p, plan, ev)
    levels = rules.collect(d, blocks, original, ev, plan, scores["profile"],
                           scores[ex.selected.app.method(plan)], d.z)
    refs = {k:plan[k] for k in ("method", "scope", "t", "b")}
    rows, groups, events, accepted = [], [], [], []
    for name, policy in meta["decisions"].items():
        keep = rules.select(levels, policy)
        alt = gate.project(d, blocks, original, ev, gain, keep)
        rows.append(dict(key=d.key, view=d.view, mode=d.mode, policy=name, **refs,
                         initial=original.replacements, replaced=alt.replacements,
                         joins=int((levels[keep, 0] > 0).sum()), splits=int((levels[keep, 1] > 0).sum()),
                         rejected=int((~keep).sum()), changed=int(ev.counts[keep].sum()), gain=alt.gain))
        groups.append(alt.group)
        events.append(alt.events)
        accepted.append(keep)
    np.savez_compressed(ex.filename(dest, d.key, d.view), names=np.array(list(meta["decisions"])),
                        groups=np.stack(groups), events=np.stack(events), blocks=ev.blocks,
                        accept=np.stack(accepted), levels=levels)
    return rows


def run(mode):
    if task_cpus() != 1:
        raise ValueError("One CPU per projection")
    root = base()
    files = paths(root, mode)
    initial, src, meta = driver(), sources(files), spec(root, mode)
    proof = verify(files[-1])
    if (proof["driver"] != diagnostic.driver() or proof["source"] != sources(files[:-1])
            or proof["choice"] != meta["reference"] or proof["proposal"] != meta["base"]):
        raise ValueError("Control not fixed")
    dest = root/f"J051-{mode}"
    dest.mkdir()
    clock, rows = {}, []
    with timed(clock, "routing"):
        route = study.routing(root, mode)
    for k in cases.KEYS:
        with timed(clock, k):
            for view in cases.views(k):
                d = cases.design(root, k, view, mode)
                rows.extend(emit(root, dest, d, route[k][0], meta))
    if len(rows) != 40*len(meta["decisions"]) or driver() != initial or sources(files) != src:
        raise ValueError("Incomplete coverage or changed settings")
    table(dest/"decisions.tsv", rows)
    finish(dest, clock, src, initial, settings=meta)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("mode", choices=cases.MODES)
    run(p.parse_args().mode)
