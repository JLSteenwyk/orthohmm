"""R353. Two new transfer panels for a single frozen R338 decision."""
from contextlib import contextmanager
import csv
import sys
from unittest.mock import patch

import marker_panel as generator
from common import HERE,REC,digest

SIZES = {12:73262701,20:73262801}
RULE = "contiguous:dominant_0.5_any:original:observed:local"
POLICY = ("rival_panel.py","rival_transfer.py","rival_stress.py","rival_real.py","rival_search.py",
          "spaced_search.py","spaced.c","rival_kernel.c","verify_spaces.py","slot_veto.py",
          "spaced_bridge.py","simulate_spaced.py","sim_cli.py","stress_cli.py","copy_method.py",
          "marker_panel.py","stress_panel.py","reserve_panel.py","family_space.py","lineage_bridge.py",
          "R338_screen.tsv","R339_intervals.tsv","R138_frozen.json")


def admissible(rows):
    expected = {(stage,condition,metric) for stage in ("stress","stress_combined")
                for condition in (*generator.CONDITIONS,"both")
                for metric in ("precision","recall","f1")}
    for r in rows:
        key = r["stage"],r["condition"],r["metric"]
        if (key not in expected or r["experiment"]!=RULE or not float(r["delta"])>=0
                or int(r["seeds"])<4 or int(r["tp_added"])<1):
            return False
        expected.remove(key)
    return not expected


def lock():
    with (HERE/"R339_intervals.tsv").open() as stream:
        if not admissible(csv.DictReader(stream,delimiter="\t")):
            raise ValueError("Prior gate failed")
    return {p:digest(HERE/p) for p in POLICY}


def design(taxa):
    start = SIZES[taxa]
    return REC/f"simulation/rival{taxa}",tuple(range(start,start+10))


@contextmanager
def study():
    with patch.object(generator,"SIZES",SIZES),patch.object(generator,"lock",lock),\
            patch.object(generator,"design",design):
        yield


def checked(taxa,sha):
    with study():
        return generator.verify(taxa,sha)


if __name__=="__main__":
    with study():
        generator.run(int(sys.argv[1]),*sys.argv[2:])
