"""J052. Development-only paired accuracy and nomination using J051 registration."""
import argparse
from collections import defaultdict

from common import task_cpus, timed
from joint_evidence import base, code, sources, finish
from joint_scores import tab
from report import table
import lineage_readback as reader
from lineage_readback import study, rules, reg
from lineage_project import cases
import scope_review as prior
from scope_review import audit, PANELS


def paths(root, mode):
    return [*study.paths(root,mode), root/f"J051-{mode}"]


def driver():
    return {**study.driver(), **code(__file__, reader)}


def extra_cost(plan):
    return ({"":0,"C":0,"P":1,"S":2}[plan["add"]] + {"":0,"R":0,"H":1,"W":2,"Q":2}[plan["drop"]]
            + int(plan["agree_add"]) + int(plan["agree_drop"]))


def score(mode, rule, observed, paired, counts):
    reasons, gains, effects = [], [], []
    if not (rule["add"] and rule["drop"]):
        reasons.append("control")
    substantial = dominant = True
    n = {}
    for label in PANELS:
        current, lower = observed[label]
        relative = paired[label][0]
        if not current["eligible"]:
            reasons.append(label+":"+current["exclusions"])
        for k in ("d_precision", "d_recall"):
            if lower[k] < 0:
                reasons.append(label+":interval_"+k)
            if relative[k] < -.005:
                reasons.append(label+":vs_J047_"+k)
            gains.append(current[k])
        effects.append(current["d_f1"])
        substantial &= relative["d_f1"] >= .002
        dominant &= min(relative[k] for k in ("d_precision","d_recall","d_f1")) > 0
        for k in ("joins","splits"):
            number = sum(int(r[k]) for r in counts if r["key"][0] == label)
            n[label+"_"+k] = number
            if number < 1:
                reasons.append(label+":no_"+k)
    if not (substantial or dominant):
        reasons.append("vs_J047_effect")
    return dict(mode=mode, policy=rule["policy"], **n, eligible=not reasons,
                min_pr=min(gains), min_f1=min(effects), cost=extra_cost(rule),
                exclusions=";".join(reasons) or "none")


def ranking(mode, results, changes, decisions):
    grid = rules.policies(mode)
    eligible, rows = [], []
    counts = defaultdict(list)
    for item in decisions:
        counts[item["policy"]].append(item)
    if set(counts) != set(grid) or set(changes) != set(grid):
        raise ValueError("Unmatched decisions")
    for name, plan in grid.items():
        row = score(mode, plan, results[name], changes[name], counts[name])
        rows.append(row)
        if row["eligible"]:
            eligible.append((-row["min_pr"], -row["min_f1"], row["cost"], name))
    return rows, grid[min(eligible)[-1]] if eligible else None


def summarize(mode, dest, observations, absolute):
    data, metrics = defaultdict(list), {}
    for name, rows in observations.items():
        if (any(r["mode"] != mode or r["policy"] != name for r in rows)
                or [(r["key"],r["view"]) for r in rows] != list(audit.WINDOWS)):
            raise ValueError("Not paired")
        data["histories"].extend(rows)
        metrics[name] = {}
        for label, keys in PANELS.items():
            summary = prior.summarize([r for r in rows if r["key"] in keys], label, absolute)
            for section, items in summary.items():
                data[section].extend(dict(mode=mode, policy=name, panel=label, **r) for r in items)
            metrics[name][label] = summary["panel"][0], {r["metric"]:r["lower"] for r in summary["intervals"]}
    ref = "R138" if absolute else "J047"
    for name, rows in data.items():
        table(dest/f"{ref}_{name}.tsv", rows)
    return metrics


def run(mode):
    if task_cpus() != 1:
        raise ValueError("Require one CPU")
    root = base()
    src, initial = sources(paths(root,mode)), driver()
    dest = root/f"J052-{mode}"
    dest.mkdir()
    clock, raw, diff = {}, defaultdict(list), defaultdict(list)
    with timed(clock, "sources"):
        folder = study.audit(root,mode)
        meta = study.spec(root,mode)
        ledger = reader.records(root,mode,meta,folder)
        decisions = list(ledger["decisions"].values())
        routes = study.study.routing(root,mode)
    for key in cases.KEYS:
        with timed(clock, key):
            for obs in cases.observed(root,key,mode):
                direct, relative = reader.evaluate(root,obs,folder,routes[key],meta,ledger)
                for collection, rows in ((raw,direct),(diff,relative)):
                    for row in rows:
                        collection[row["policy"]].append(row)
    if any(ledger.values()):
        raise ValueError("Incomplete readback")
    with timed(clock, "summary"):
        summaries = summarize(mode,dest,raw,True)
        changes = summarize(mode,dest,diff,False)
        comparison, chosen = ranking(mode,summaries,changes,decisions)
        table(dest/"ranking.tsv",comparison)
    if src != sources(paths(root,mode)) or initial != driver():
        raise ValueError("Changed inputs during readback")
    finish(dest,clock,src,initial,settings=meta,chosen=chosen)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("mode", choices=cases.MODES)
    run(p.parse_args().mode)
