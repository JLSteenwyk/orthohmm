"""R907. Empirical benefit versus worst precision shortfall; no policy selection."""
from collections import defaultdict
from itertools import groupby, product
from operator import itemgetter

from common import HERE
from observed_limits import decisions
from report import table
import tradeoffs as dev


def frontier(rows, objective):
    """Minimize cost, maximize objective; keep profiles tied at the same coordinate."""
    best = -1.
    for x, entries in groupby(sorted(rows, key=itemgetter("cost")), key=itemgetter("cost")):
        entries = list(entries)
        y = max(r[objective] for r in entries)
        if y > best:
            winners = [r for r in entries if r[objective] == y]
            yield x, y, winners
            best = y


def priced(items, bounds, guard):
    for t in items:
        dp = min(t["min_dp_"+b] for b in bounds)
        df = min(t["min_df_"+b] for b in bounds)
        if not guard or df >= 0:
            yield dict(cost=max(0., -dp), worst_f1=df, **t)


def omission(rows, objective, screens):
    """Leaving out a screen is different from leaving out one of its rules."""
    top = defaultdict(lambda: -1.)
    for r in rows:
        k = r["run"]
        top[k] = max(top[k], r[objective])
    for k in sorted(screens):
        v = max((v for name, v in top.items() if name != k), default=None)
        yield dict(omitted=k, best_without=v)


def profiles(rows):
    keys = [e+"_"+m for e in dev.ENDPOINTS for m in ("precision", "recall")]
    return len({tuple(r[k] for k in keys) for r in rows})


def report(cases):
    leaders, changes, bounds, outputs = [], [], [], []
    fields = [ep+"_"+k for ep in dev.ENDPOINTS for k in dev.FIELDS]
    for mode in ("seq", "phy"):
        data = cases[mode]
        screens = {r["run"] for r in data}
        for extra, guard, goal in product((False,True), (False,True), ("mean_F1","mean_R")):
            comparison = ["canonical", "historical"]+["selected"]*int(extra)
            eligible = list(priced(data,comparison,guard))
            info = dict(mode=mode, reference="all" if extra else "initial", keep_f1=int(guard), outcome=goal)
            for x, y, tied in frontier(eligible,goal):
                bounds.append(dict(**info, cost=x, score=y, tied=len(tied), vectors=profiles(tied),
                                   screens=len({r["run"] for r in tied})))
                for z in tied:
                    leaders.append(dict(**info, cost=x, score=y, screen=z["run"], rule=z["experiment"],
                                        min_df=z["worst_f1"], **{k:z[k] for k in
                                        ("mean_P","mean_R","mean_F1","mean_rank",*fields)}))
            for cap in ("zero", "open"):
                pool = [r for r in eligible if not r["cost"] or cap=="open"]
                label = dict(**info, cost_limit=cap)
                reduced = list(omission(pool,goal,screens))
                changes.extend(dict(**label, **r) for r in reduced)
                subset = [r["best_without"] for r in reduced if r["best_without"] is not None]
                best = max(r[goal] for r in pool)
                leaders_here = [r for r in pool if r[goal] == best]
                outputs.append(dict(**label, entries=len(pool), profiles=profiles(pool),
                                    active_screens=len({r["run"] for r in pool}),
                                    screens=len(screens), best=best, ties=len(leaders_here),
                                    lowest_cost_at_best=min(r["cost"] for r in leaders_here),
                                    available_omissions=len(subset), omit_low=min(subset,default=None),
                                    omit_high=max(subset,default=None), affected=sum(v<best for v in subset)))
    return dict(frontiers=bounds, leaders=leaders, omissions=changes, summary=outputs)


def run():
    base = dev.baseline_panel()
    ctrl = dict(canonical=base, historical=dev.load(),
                selected=dev.compose(base,dev.CHECKPOINTS["R134-supported"]))
    screens = list(dev.rows(HERE/"R645_sources.tsv"))
    if not all(r["scope"] in ("full","pre","qfo_conditional") for r in screens):
        raise ValueError("Unexpected scope")
    cases = defaultdict(list)
    for r in decisions([s for s in screens if s["scope"]!="qfo_conditional"],ctrl):
        cases[r["mode"]].append(r)
    if {k:len(v) for k,v in cases.items()} != {"phy":8554,"seq":1969}:
        raise ValueError("Development set")
    for k,rows in report(cases).items():
        table(HERE/f"R907_{k}.tsv",rows)


if __name__=="__main__":
    run()
