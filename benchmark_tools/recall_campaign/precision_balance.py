"""R720b. Exact accounting of precision/recall changes, not causal attribution."""
from math import fsum
from statistics import mean

from common import HERE
from endpoint_tables import keyed
from report import table
from validation_register import C, check, movement, records


def component(n, c, prior=0):
    """Split a ratio difference into changes in hits and errors at the final denominator."""
    tp = c["retained_tp"] + c["lost_tp"] + prior
    fp = c["retained_fp"] + c["removed_fp"] + prior
    new_tp = c["retained_tp"] + c["added_tp"] + prior
    new_fp = c["retained_fp"] + c["added_fp"] + prior
    total = n + 2 * prior
    denom = new_tp + new_fp
    if (min(c.values()) < 0 or min(tp + fp, denom, total) <= 0
            or max(tp, new_tp) > n + prior + 1.e-10):
        raise ValueError("Inconsistent contingency table")
    p = tp / (tp + fp)
    # For T/S, delta = (delta T - P0 * delta S) / S1.
    values = dict(p0=p, p1=new_tp / denom, r0=tp / total, r1=new_tp / total,
                  union_precision=(tp + c["added_tp"]) / (denom + c["lost_tp"] + c["removed_fp"]),
                  union_recall=(tp + c["added_tp"]) / total,
                  p_added_tp=(1 - p) * c["added_tp"] / denom,
                  p_added_fp=-p * c["added_fp"] / denom,
                  p_lost_tp=-(1 - p) * c["lost_tp"] / denom,
                  p_removed_fp=p * c["removed_fp"] / denom,
                  r_added_tp=c["added_tp"] / total, r_lost_tp=-c["lost_tp"] / total)
    for name in ("p", "r"):
        check(values[name+"1"] - values[name+"0"],
              fsum(x for k, x in values.items() if k.startswith(name + "_")), name)
    return values


def panel(row):
    mode, setting = row["mode"], row["setting"]
    item, = records("R493_deltas", mode=mode, endpoint=setting)
    if setting in ("VGNC", "TreeFam-A"):
        return [component(int(item["positive_n"]), movement(item), 2 if setting == "TreeFam-A" else 0)]
    units = records("R720a_moves", endpoint=setting, mode=mode)
    if len(units) != int(row["n"]):
        raise ValueError("Family count mismatch")
    if setting == "SwissTrees":
        return [component(float(u["positives"]), movement(u), 2) for u in units]
    def weighted(key):
        return fsum(float(r["weight"]) * float(r[key]) for r in units)
    return [component(weighted("positives"), {k: weighted(k) for k in C})]


def contrasts(row):
    mode, name, case = row["mode"], row["study"], row["setting"]
    if name == "principal":
        return panel(row)
    if name in ("AtAlpha", "TGD", "YGOB"):
        if name == "YGOB":
            x, = records("R158_scores", arm="control", mode=mode)
        else:
            x, = records("R510_scores", dataset="plant" if name == "AtAlpha" else "fish",
                          arm="original", mode=mode, endpoint=row["product"], scope="pooled", subset="high")
        return [component(int(x["tp"]) + int(x["fn"]), movement(row))]
    inputs = []
    if name in ("Zombi_70", "Zombi_10"):
        ref = "R150" if name == "Zombi_70" else "R152"
        for r in records(ref + "_paired", mode=mode):
            if case not in ("all", r["condition"]):
                continue
            c = movement(dict(r, retained_tp=int(r["control_tp"])-int(r["removed_tp"]),
                              retained_fp=int(r["control_fp"])-int(r["removed_fp"])))
            inputs.append((int(r["control_tp"]) + int(r["control_fn"]), c))
    elif name.startswith("founder_"):
        for r in records("R466_strata", taxa=name.split("_")[1], condition=case, endpoint="native",
                         baseline="control", method="recovery", block="all"):
            inputs.append((int(r["tp"]) + int(r["fn"]), movement(r)))
    elif name.startswith("order_"):
        cuts = dict(mode=mode, scope=name.split("_")[1], context=case)
        old = keyed(records("R487_scores", arm="control", **cuts), "seed")
        for r in records("R487_contrasts", effect="recovery", **cuts):
            ref = old[r["seed"],]
            inputs.append((int(ref["tp"]) + int(ref["fn"]), movement(r)))
    else:
        raise ValueError("Unknown contrast")
    for k in C:
        check(sum(c[k] for _, c in inputs), row[k], k)
    return [component(n, changes) for n, changes in inputs]


def summary(row):
    terms = contrasts(row)
    means = {k: mean(t[k] for t in terms) for k in terms[0]}
    rounding = row["setting"] in ("SwissTrees", "TreeFam-A")
    for k, name in (("p", "precision"), ("r", "recall")):
        def output(key):
            return round(means[key], 8) if rounding else means[key]
        check(output(k+"0"), row[name+"_control"], name)
        check(output(k+"1"), row[name+"_recovery"], name)
        change = fsum(v for field, v in means.items() if field.startswith(k+"_"))
        error = float(row[name+"_delta"]) - change
        if abs(error) > (1.01e-8 if rounding else 1.e-12):
            raise ValueError(("Unexplained change", name))
        means[k + "_roundoff"] = error
    result = {k: row[k] for k in ("study", "setting", "mode", "estimator")}
    # A set union on the scored labels, not necessarily realizable by an inference method.
    return dict(**result, ratios=len(terms), **means)


def run():
    results = [summary(row) for row in records("R719_contrasts")]
    if len(results) != 54:
        raise ValueError("Incomplete transfer contrasts")
    table(HERE / "R720b_balance.tsv", results)


if __name__ == "__main__":
    run()
