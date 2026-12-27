"""R806. Gate sensitivity to reduced development coverage, not cross-validation.

All endpoints may have affected rule design. Do not promote a rule from this
analysis. Count unique full precision/recall profiles, not repeated settings.
"""
from collections import defaultdict
from statistics import mean

from tradeoffs import HERE, ENDPOINTS, FIELDS, digest, rows, table, trials

MASKS = {ep: (ep,) for ep in ENDPOINTS}
MASKS.update(QfO=ENDPOINTS[1:4], supporting=ENDPOINTS[3:])
REFERENCES = ("R002", "historical", "R134-supported")


def panels():
    result = {r: defaultdict(dict) for r in REFERENCES}
    for row in rows(HERE / "BENCHMARK_SUMMARY.tsv"):
        ref = row["experiment"]
        if ref not in result:
            continue
        arm = result[ref][row["mode"]]
        ep = row["benchmark"]
        if ep in arm:
            raise ValueError("Duplicate reference score")
        arm[ep] = tuple(float(row[m]) for m in FIELDS)
    for methods in result.values():
        if set(methods) != {"OrthoHMM2-Seq", "OrthoHMM2-Phy"} or any(
                set(scores) != set(ENDPOINTS) for scores in methods.values()):
            raise ValueError("Reference mismatch")
    return result


def vectors(sources, refs):
    seen = {"phy": {}, "seq": {}}
    for record in sources:
        if record["scope"] == "qfo_conditional":
            continue
        name = record["screen"]
        if record["scope"] not in ("pre", "full") or any(
            digest(HERE / f"{name}_{k}.tsv") != record[k + "_sha"] for k in ("scores", "screen")
        ):
            raise ValueError("Changed screen: " + name)
        data = list(trials(name, refs["R002"], refs["R134-supported"]))
        if len(data) != int(record["arms"]):
            raise ValueError("Incomplete screen")
        for mode, _, values in data:
            key = tuple(values[e][:2] for e in ENDPOINTS)
            if seen[mode].setdefault(key, values) != values:
                raise ValueError("Identical P/R vectors with different F1")
    return {m: list(v.values()) for m, v in seen.items()}


def deficits(item, target, keys):
    return tuple(min(item[k][i] - target[k][i] for k in keys) for i in (0, 2))


def describe(data, target, masked):
    visible = [e for e in ENDPOINTS if e not in masked]
    if not masked or not visible or not set(masked) <= set(ENDPOINTS):
        raise ValueError("Invalid mask")
    passed = [v for v in data if min(deficits(v, target, visible)) >= 0]
    if not passed:
        raise ValueError("No eligible vector")
    best = max(mean(v[k][2] for k in visible) for v in passed)
    tied = [v for v in passed if mean(v[k][2] for k in visible) == best]
    # A visible tie can conceal gains, losses or both on other endpoints.
    # Do not resolve it using the omitted scores.
    for label, sample in (("pass", passed), ("max_visible_F1", tied)):
        changes = [deficits(v, target, masked) for v in sample]
        p = sum(a < 0 for a, _ in changes)
        f = sum(b < 0 for _, b in changes)
        both = sum(a < 0 and b < 0 for a, b in changes)
        yield dict(subset=label, full_vectors=len(sample),
                   visible_vectors=len({tuple(v[k][:2] for k in visible) for v in sample}),
                   any_P_loss=p, any_F1_loss=f, both=both, fail=p+f-both,
                   pass_all=len(sample)-p-f+both,
                   worst_dP=min(a for a, _ in changes),
                   worst_dF1=min(b for _, b in changes),
                   best_visible_F1=best)


def audit(data, mode, refs, limits):
    arm = "OrthoHMM2-" + mode.title()
    if len(data) != limits["any"]:
        raise ValueError("Unexpected number of unique score vectors")
    for gate, names in (("initial_point", REFERENCES[:2]), ("all_point", REFERENCES)):
        target = {k: tuple(max(refs[r][arm][k][i] for r in names) for i in range(3))
                  for k in ENDPOINTS}
        for omitted, keys in MASKS.items():
            for r in describe(data, target, keys):
                if r["subset"] == "pass" and r["pass_all"] != limits[gate]:
                    raise ValueError("Point guard disagrees with R646")
                yield dict(mode=mode, gate=gate, omitted=omitted, **r)


def run():
    refs = panels()
    groups = vectors(rows(HERE / "R645_sources.tsv"), refs)
    limits = list(rows(HERE / "R646_limits.tsv"))
    result = []
    for mode, group in groups.items():
        counts = {v["filter"]: int(v["vectors"]) for v in limits
                  if v["scope"] == "all_complete" and v["mode"] == mode}
        result.extend(audit(group, mode, refs, counts))
    table(HERE / "R806_omissions.tsv", result)


if __name__ == "__main__":
    run()
