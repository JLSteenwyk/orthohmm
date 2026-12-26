"""R381. Predeclared independent variable-length challenges for one fixed R379 rule."""
from contextlib import contextmanager
import csv
import sys
from unittest.mock import patch

import marker_panel as generator
from common import HERE,REC,digest

CHOICE = "contiguous:separated:any:moderate:once:join"
SIZES = {12:73263601,20:73263701}
BLOCKS = range(3)
POLICY = ("track_replication.py","track_scores.py","track_occupancy.py","track_panel.py","track_development.py",
    "copy_witnesses.py","copy_quartets.py","copy_decision.py","rival_stress.py","rival_real.py","rival_search.py",
    "spaced_search.py","spaced.c","rival_kernel.c","verify_spaces.py","slot_veto.py","spaced_bridge.py",
    "simulate_spaced.py","sim_cli.py","stress_cli.py","copy_method.py","marker_panel.py","stress_panel.py",
    "reserve_panel.py","family_space.py","lineage_bridge.py","R338_screen.tsv","R378_screen.tsv",
    "R379_screen.tsv","R380_scores.tsv","R138_frozen.json")


def winner(name):
    with (HERE/name).open() as stream:
        return [v for v in csv.DictReader(stream,delimiter="\t") if v["experiment"]==CHOICE]


def qualify(a,b,c):
    if len(a)!=1 or len(b)!=1 or len(c)!=14 or a[0]["feasible"]!="True":
        return False
    if b[0]["advance"]!="True" or not float(b[0]["d_mean"])>=.002:
        return False
    if not all(float(b[0][k])>=0 for k in ("min_dp","min_dr","min_df")):
        return False
    cohorts = {r["stage"] for r in c}
    conditions = {r["condition"] for r in c}
    return (cohorts=={"dev","validation"} and len(conditions)==7 and
        len({(r["stage"],r["condition"]) for r in c})==14 and
        all(r["adheres"]=="True" and int(r["declines"])==0 for r in c) and
        sum(int(r["n"]) for r in c)==98 and sum(int(r["added_tp"]) for r in c)==5796 and
        sum(int(r["added_fp"]) for r in c)==0)


def lock():
    if not qualify(*(winner(f) for f in ("R378_screen.tsv","R379_screen.tsv","R380_scores.tsv"))):
        raise ValueError("Required confirmations failed")
    return {p:digest(HERE/p) for p in POLICY}


def design(taxa,block):
    if block not in BLOCKS:
        raise ValueError("Unregistered block")
    start = SIZES[taxa]+10*block
    return REC/f"simulation/tracks{taxa}b{block}",tuple(range(start,start+10))


@contextmanager
def study(block):
    with patch.object(generator,"SIZES",SIZES),patch.object(generator,"lock",lock),\
            patch.object(generator,"design",lambda taxa:design(taxa,block)):
        yield


def checked(taxa,block,sha):
    with study(block):
        return generator.verify(taxa,sha)


if __name__=="__main__":
    with study(int(sys.argv[2])):
        generator.run(int(sys.argv[1]),*sys.argv[3:])
