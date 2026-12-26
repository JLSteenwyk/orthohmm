"""R214: paired histories for the already locked R211 combined method."""
import sys
from unittest.mock import patch

from common import HERE,REC,digest,read,write

SEEDS=tuple(range(73261901,73261911))
ROOT=REC/"simulation/stress_combined"
CHOICE="M1L1T1"
METHOD=("event_transfer.py","combinations_panel.py","placement_evidence.py","relative_divergence.py",
        "quartets.py","teacher_evidence.py","teacher_fit.py","teacher_merge.py","teacher_votes.py",
        "ancestral.py","R211_screen.tsv","R211_scores.tsv","R138_frozen.json")


def lock():
    return {key:digest(HERE/key) for key in METHOD}


def run(sha=None):
    import stress_spaced as driver
    stamp=lock()
    with patch.object(driver,"ROOT",ROOT),patch.object(driver,"SEEDS",SEEDS),patch.object(driver,"CHOICE",CHOICE):
        driver.run(sha)
    record=read(ROOT/"binding.json")
    if record["choice"]!=CHOICE or stamp!=lock() or record["verified"]!=digest(ROOT/"verified.json"):
        raise ValueError("Changed transfer target")
    write(ROOT/"target.json",dict(method=stamp,generator=digest(__file__),panel=digest(ROOT/"binding.json")))
    print("locked",digest(ROOT/"target.json"))


if __name__=="__main__":
    run(*sys.argv[1:])
