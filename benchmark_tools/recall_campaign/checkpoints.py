"""Joint ranks and comparable endpoints for registered development milestones."""
from copy import deepcopy

from common import HERE
from panel import ENDPOINTS, load, rows
from report import baseline_panel,comparison,table

# Always substitute both OrthoHMM arms in the same 10-method comparison.
CHECKPOINTS={
    "R040-additive": (("R040","3:margin_similar:mutual:none"),
                      ("R040","3:either_strong:d100g05c15l75:none")),
    "R040-with-cuts": (("R040","3:margin_similar:mutual:45_unique_peel"),
                       ("R040","3:either_strong:d100g05c15l75:none")),
    "R060-stable": (("R060","3:margin_similar:mutual:original"),
                    ("R060","3:average_ordinary_matched:5copy-0-dense:equal")),
    "R068-stable": (("R068","3:margin_similar:mutual:original"),
                    ("R068","3:average_ordinary_matched:5copy-0-dense:equal")),
    "R069-stable": (("R069","3:margin_similar:mutual:original"),
                    ("R069","3:either_matched:5copy-0-dense:equal")),
    "R077-dual": (("R077","3:either_many:mutual:original"),
                  ("R077","3:average_ordinary_matched:5copy-0-dense:equal")),
    "R090-backbone": (("R090","0.15_10_2_0.5"),
                      ("R069","3:either_matched:5copy-0-dense:equal")),
    "R090-duplication": (("R090","0.15_10_2_0.5"),("R084","ratio_0.0_0.0")),
    "R134-supported": (("R134","unrestricted"),("R134","few_and_unseen")),
}


def compose(base,records):
    panel=deepcopy(base)
    for mode,(run,label) in zip(("seq","phy"),records,strict=True):
        scores=[r for r in rows(HERE/(run+"_scores.tsv")) if r["mode"]==mode and r["experiment"]==label]
        if len(scores)!=len(ENDPOINTS) or {r["endpoint"] for r in scores}!=set(ENDPOINTS):
            raise ValueError((run,label,mode))
        for r in scores:
            panel["OrthoHMM2-"+mode.title()][r["endpoint"]]=tuple(float(r[k]) for k in ("precision","recall","f1"))
    return panel


def update():
    base=baseline_panel()
    panels={"historical":load(),"R002":base}
    for name,records in CHECKPOINTS.items():
        panels[name]=compose(base,records)
    data,summary=[],[]
    for label,panel in panels.items():
        a,b=comparison(label,panel,base)
        data.extend(a)
        summary.extend(b)
    table(HERE/"BENCHMARK_SUMMARY.tsv",data)
    table(HERE/"AGGREGATES.tsv",summary)


if __name__=="__main__":
    update()
