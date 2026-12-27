"""R902. Preserve the historical R719 receipt, correct its YGOB Phy label for reuse."""
from itertools import product

from common import HERE
from endpoint_tables import keyed
from report import table
from validation_register import M, MODES, check, records


def publication_rows():
    scores = keyed(records("R158_scores"), "mode", "arm")
    cells = keyed(records("R662_cells", endpoint="YGOB"), "cell")
    reread = keyed(records("R827_scores", endpoint="YGOB"), "configuration", "arm")
    source = records("R719_contrasts")
    contrasts = keyed(source, "study", "setting", "mode")
    if len(contrasts) != 54 or len(reread) != 4 or len(scores) != 4:
        raise ValueError("Incomplete coverage")

    for mode, arm in product(MODES, ("control", "recovery")):
        name = "OrthoHMM2-" + mode.title()
        key = mode + "_recovery" if arm == "recovery" else {"phy":"expanded_phy", "seq":"seq"}[mode]
        a, b, c = scores[mode, arm], cells[key,], reread[name, arm]
        if b["unit"] != "membership" or c["parser"] != "named" or c["pairs"] != "NA":
            raise ValueError("Wrong YGOB source")
        row = contrasts["YGOB", "all", mode]
        check(c["units"], row["n"], "pillars")
        check(a["pillars"], row["n"], "pillars")
        for field in (*M, "tp", "fp", "fn", "groups"):
            check(a[field], b[field], field)
            check(a[field], c[field], field)
        for metric in M:
            check(row[metric + "_" + arm], a[metric], metric)

    corrected = []
    for r in source:
        group = (r["study"] == "YGOB" or r["setting"] in ("OrthoBench", "Three Kingdoms")
                 or r["mode"] == "seq")
        expected = "membership" if group else "native"
        if (r["product"] != expected) != (r["study"] == "YGOB" and r["mode"] == "phy"
                                           and r["product"] == "native"):
            raise ValueError(("Unexpected product", r))
        corrected.append(dict(r, product=expected))
    return corrected


def run():
    table(HERE / "R902_contrasts.tsv", publication_rows())


if __name__ == "__main__":
    run()
