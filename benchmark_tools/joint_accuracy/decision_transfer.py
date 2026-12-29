"""Transfer of a structured intervention using fixed J024 and J039 estimates."""
from statistics import mean

import numpy as np

from common import timed
from joint_evidence import code
import paired_series
import scope_apply as upstream
from scope_apply import logic, previous, assignment


def driver():
    return {**upstream.driver(), **code(__file__)}


def evaluate(d, settings, intervention):
    blocks = assignment.prepare(d, "linked")
    result, p, info = intervention(d, blocks, d.z, settings)
    active = result.called(d.called)
    keys = d.code()
    guide = dict(left=d.guide[0], right=d.guide[1]) if d.mode == "phy" else {}
    return dict(group=result.group, events=result.events, prior_group=d.group, sp=d.sp,
                added=np.sort(keys[active & ~d.called]), dropped=np.sort(keys[d.called & ~active]),
                x=d.tasks.x, y=d.tasks.y, called=d.called, probability=p, **guide), info


def forecast(folder, dest, key, view, settings, threads, clock, intervention):
    mode = settings[0]["mode"]
    initial = logic.inputs(folder, mode)
    with timed(clock, view+":features"):
        d, stats = logic.design(folder, key, view, previous.original.blueprint(mode), threads)
    with timed(clock, view+":predict"):
        data, out = evaluate(d, settings, intervention)
    with timed(clock, view+":seal"):
        np.savez_compressed(dest/f"{view}.npz", **data)
    if initial != logic.inputs(folder, mode):
        raise ValueError("Controls changed")
    return dict(key=key, view=view, mode=mode, **stats, **out), initial


def additional(panel, stage, rows, summary):
    """Apply the extra J048 checks identically to later, separately registered series."""
    keys = panel.KEYS[stage]
    expected = {k:panel.specification(k)["rate"] for k in keys}
    rates = set(expected.values())
    views = ("stress",) if stage == next(iter(panel.KEYS)) else paired_series.gates.VIEWS
    if (len(rates) != 2 or len(rows) != len(keys)*len(views)
            or {(r["key"], r["view"]) for r in rows} != {(k,v) for k in keys for v in views}
            or any(r["scale"] != expected[r["key"]] for r in rows)):
        raise ValueError("Malformed independent comparison")
    issues = [] if summary["reasons"] == "none" else summary["reasons"].split(",")
    for field in ("d_gene_p","d_gene_r","founder_d_precision","other_d_precision"):
        if mean(r[field] for r in rows) != summary[field]:
            raise ValueError("Inconsistent mean")
        if summary[field] < 0:
            issues.append(field)
    for field in ("d_precision","d_recall"):
        low = min(mean(r[field] for r in rows if r["scale"] == v) for v in rates)
        summary["min_rate_"+field] = low
        if low < 0:
            issues.append("min_rate_"+field)
    if issues:
        summary.update(status="reject", reasons=",".join(dict.fromkeys(issues)))
