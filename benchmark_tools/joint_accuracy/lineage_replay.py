"""J053. Check the fixed directional rule in the deployment code, without a new fit."""
import argparse

import numpy as np

from common import task_cpus, timed, read
from joint_evidence import base, code, finish, sources, verify
from joint_scores import tab
from report import table
import decision_transfer as transfer
import lineage_choice as choice
from lineage_choice import review, cases, rules, reg, study
from lineage_project import ex, gate


def driver():
    return {**choice.driver(), **transfer.driver(), **code(__file__)}


def paths(root, mode):
    return [*review.paths(root,mode), root/f"J052-{mode}", root/choice.SELECTION]


def decision(root, mode):
    folder = root/choice.SELECTION
    seal = verify(folder)
    meta = verify(root/f"J052-{mode}")
    selection = read(folder/"choice.json")
    if (mode not in cases.MODES or set(selection) != set(cases.MODES)
            or seal["driver"] != choice.driver() or seal["source"] != sources(choice.paths(root))
            or seal["choice"] != selection or read(ex.lock.HERE/"J052_choice.json") != selection
            or meta["settings"] != study.spec(root,mode) or meta["chosen"] != selection[mode]
            or meta["driver"] != review.driver() or meta["source"] != sources(review.paths(root,mode))
            or not selection[mode] or selection[mode] != rules.policies(mode)[selection[mode]["policy"]]):
        raise ValueError("Unselected or changed decision")
    return selection[mode]


def intervention(d, blocks, z, settings):
    rule, primary = settings
    if rule.get("mode") != d.mode or rule != rules.policies(d.mode).get(rule.get("policy")):
        raise ValueError("Unexpected direction rule")
    plan = primary[0]
    p, q, scores = transfer.upstream.models(d, blocks, z, primary)
    raw = ex.project.method_scores(scores, plan["method"], len(d.called))
    proposed = ex.project.project(d, blocks, scores, plan)[0]
    ev = gate.evidence.collect(d, blocks, proposed, p, q, z)
    gains = gate.gains(d, blocks, proposed, raw, plan, ev)
    levels = rules.collect(d, blocks, proposed, ev, plan, p, q, z)
    keep = rules.select(levels, rule)
    final = gate.project(d, blocks, proposed, ev, gains, keep)
    return final, raw, dict(initial=len(ev.blocks), edits=final.replacements, ambiguous=final.ambiguous,
                            greedy_splits=final.large, joins=int(np.sum(levels[keep,0] > 0)),
                            splits=int(np.sum(levels[keep,1] > 0)))


def evaluate(d, settings):
    return transfer.evaluate(d, settings, intervention)


def run(mode):
    if task_cpus() != 1:
        raise ValueError("Require one CPU")
    root = base()
    src, initial = sources(paths(root,mode)), driver()
    rule = decision(root,mode)
    plan = ex.lock.decision(root,mode)
    projection = study.audit(root,mode)
    def history(folder, name):
        return reg.unique((r for r in tab(folder/name) if r["policy"] == rule["policy"]), ("key","view"))
    prior = history(root/f"J052-{mode}", "R138_histories.tsv")
    counts = history(projection, "decisions.tsv")
    first, second = ex.project.verify_scores(root,mode)
    dest = root/f"J053-{mode}"
    dest.mkdir()
    clock, rows = {}, []
    with timed(clock, "tables"):
        if ex.lock.load(root,mode)[0] != plan:
            raise ValueError("Full refit changed")
    for k in cases.KEYS:
        with timed(clock, k):
            settings = rule, ex.selected.settings(first[k],second[k],plan)
            for obs in cases.observed(root,k,mode):
                d = obs.design
                data, stats = evaluate(d,settings)
                fitted = ex.selected.fit.scores(root,first,second,d)
                p = ex.project.method_scores(fitted,plan["method"],len(d.called))
                with np.load(ex.filename(projection,k,d.view), allow_pickle=False) as f:
                    i, = np.flatnonzero(f["names"] == rule["policy"])
                    original = f["groups"][i], f["events"][i]
                ex.selected.previous.same(d,data,original,p)
                ref = prior.pop((k,d.view))
                check = ex.selected.previous.assess.compare(obs,data)
                reg.exact(ref, {c:v for c,v in check.items() if c in ref})
                reg.exact(counts.pop((k,d.view)),dict(replaced=stats["edits"],
                          **{c:stats[c] for c in ("joins","splits","initial")}))
                rows.append(dict(key=k,mode=mode,view=d.view,policy=rule["policy"],links=len(p),
                                 added=len(data["added"]),removed=len(data["dropped"]),**stats))
    if prior or counts or len(rows)!=40 or initial!=driver() or src!=sources(paths(root,mode)):
        raise ValueError("Incomplete or changed replay")
    table(dest/"replay.tsv",rows)
    finish(dest,clock,src,initial,choice=rule,proposal=plan)


def load(root,mode):
    rule = decision(root,mode)
    primary = ex.lock.load(root,mode)
    pins = [root/f"J053-{mode}",root/f"J039-lock-{mode}",root/f"J024-lock-{mode}",root/f"J039-replay-{mode}"]
    proof = verify(pins[0])
    if (proof["driver"] != driver() or proof["source"] != sources(paths(root,mode))
            or proof["choice"] != rule or proof["proposal"] != primary[0]):
        raise ValueError("No verified numeric replay")
    return (rule,primary),pins


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("mode",choices=cases.MODES)
    run(p.parse_args().mode)
