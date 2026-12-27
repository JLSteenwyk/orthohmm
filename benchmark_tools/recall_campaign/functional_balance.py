"""R721: distinguish changes in the composition of scored calls from annotation values."""
from common import HERE
from endpoint_tables import keyed
from report import table
from validation_register import check, records, MODES


def assess(row):
    scored, retained, unique = (int(row[k]) for k in ("scored", "retained_scored", "unique_scored"))
    if retained + unique != scored or not 0 < scored <= int(row["submitted"]):
        raise ValueError("Inconsistent score counts")
    both = int(row["both_scored"])
    sampled = row["metric"] == "FAS"
    if ((row["sample"] == "True") != sampled or not 0 < both <= retained or
            (not sampled and both != retained) or int(row["changed_shared"])):
        raise ValueError("Shared values or coverage changed")
    check(scored / int(row["submitted"]), row["fraction"], "fraction")
    raw = (retained*float(row["retained_mean"]) + unique*float(row["unique_mean"])) / scored
    check(raw, row["raw_mean"], "reconstructed score")
    if abs(raw - float(row["score"])) > 1.01e-8:
        raise ValueError("Different official score")
    return raw


def contrasts():
    data = keyed(records("R175_composition"), "mode", "arm", "metric")
    fresh = keyed(records("R175_identity"), "mode")
    official = keyed(records("R175_scores"), "mode", "arm", "endpoint")
    reference = keyed(records("R492_audit", dataset="qfo"), "mode", "arm", "endpoint")
    if len(data) != 12 or len(official) != 12 or len(reference) != 12:
        raise ValueError("Missing evaluations")
    for mode in MODES:
        for metric in ("GO", "EC", "FAS"):
            a, b = [data[mode, arm, metric] for arm in ("control", "candidate")]
            if b["pair_sha"] != fresh[mode,]["pair_sha"] or b["submitted"] != fresh[mode,]["pairs"]:
                raise ValueError("Wrong candidate file")
            for entry in (a, b):
                arm = "control" if entry["arm"] == "control" else "recovery"
                for e in ("VGNC", "SwissTrees", "TreeFam-A"):
                    score = official[mode, entry["arm"], e]
                    baseline = reference[mode, arm, e]
                    if any(score[k] != entry[k] for k in ("pair_sha", "submitted", "assessment", "genes_sha")):
                        raise ValueError("Unmatched assessments")
                    for k in ("precision", "recall", "f1"):
                        check(score[k], baseline[k], (e, k))
            if any(a[k] != b[k] for k in ("both_scored", "shared_mean", "genes_sha")):
                raise ValueError("Unpaired evaluation")
            raw = assess(b) - assess(a)
            # For FAS the two retained subsets themselves differ. Quantify, never pair them.
            retained = float(b["retained_mean"]) - float(a["retained_mean"])
            old_shift, new_shift = (int(r["unique_scored"]) / int(r["scored"]) *
                                    (float(r["unique_mean"]) - float(r["retained_mean"])) for r in (a, b))
            check(retained + new_shift - old_shift, raw, "composition")
            yield dict(mode=mode, metric=metric, sampled=metric=="FAS",
                       control=float(a["score"]), recovery=float(b["score"]),
                       delta=float(b["score"])-float(a["score"]),
                       control_n=int(a["scored"]), recovery_n=int(b["scored"]),
                       control_submitted=int(a["submitted"]), recovery_submitted=int(b["submitted"]),
                       control_fraction=float(a["fraction"]), recovery_fraction=float(b["fraction"]),
                       common_n=int(b["both_scored"]), changed_shared=int(b["changed_shared"]),
                       common_mean=float(b["shared_mean"]), removed_scored=int(a["unique_scored"]),
                       added_scored=int(b["unique_scored"]), removed_mean=float(a["unique_mean"]),
                       added_mean=float(b["unique_mean"]), raw_delta=raw,
                       removed_component=-old_shift, added_component=new_shift,
                       retained_sample_component=retained)


def run():
    table(HERE / "R721_functional.tsv", list(contrasts()))


if __name__ == "__main__":
    run()
