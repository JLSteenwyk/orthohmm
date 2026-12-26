"""R316a. Ten unseen paired histories for a single, locked sequence experiment."""
import csv
from contextlib import contextmanager
import sys
from unittest.mock import patch

import marker_panel as generator
from common import HERE,REC,digest

TAXA = 40
FIRST = 73262501
# Zombi substitutes "complete" in the entire path, not only the tree name.
ROOT = REC/"simulation/copy40"
CHOICE = "bridge_complete"
POLICY = ("complete_panel.py","complete_bridge.py","complete_stress.py","marker_panel.py",
          "parallel_support.py","lineage_votes.py","screen_signed.py","backbone.py",
          "spaced_bridge.py","spaced_search.py","signed_transfer.py","signed_small.py",
          "simulate_spaced.py","copy_method.py","stress_panel.py","reserve_panel.py",
          "R314_screen.tsv","R315_summary.tsv","R138_frozen.json","sim_cli.py","stress_cli.py")


def eligible(real,stress):
    selected = [r for r in real if r["advance"]=="True"]
    test = [r for r in stress if r["experiment"]==CHOICE]
    return (len(selected)==1 and selected[0]["experiment"]==CHOICE and
            selected[0]["split_lost_tp"]=="0" and len(test)==2 and
            {r["condition"] for r in test}==set(generator.CONDITIONS) and
            all(r["qualified"]=="True" and r["complete"]=="10" and
                min(float(r[k]) for k in ("d_precision","d_recall","d_f1"))>=0 for r in test)
            and all(any(int(r[k])>0 for r in test) for k in ("splits","joins")))


def lock():
    with (HERE/"R314_screen.tsv").open() as real,(HERE/"R315_summary.tsv").open() as stress:
        if not eligible(csv.DictReader(real,delimiter="\t"),csv.DictReader(stress,delimiter="\t")):
            raise ValueError("Failed R314-R315 conditions")
    return {p:digest(HERE/p) for p in POLICY}


def design(taxa):
    if taxa!=TAXA:
        raise ValueError("Unregistered panel")
    return ROOT,tuple(range(FIRST,FIRST+10))


@contextmanager
def study():
    with patch.object(generator,"SIZES",{TAXA:FIRST}),patch.object(generator,"lock",lock),\
            patch.object(generator,"design",design):
        yield


def checked(sha):
    with study():
        return generator.verify(TAXA,sha)


if __name__=="__main__":
    with study():
        generator.run(TAXA,*sys.argv[1:])
