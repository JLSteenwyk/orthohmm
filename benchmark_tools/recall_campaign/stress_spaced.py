"""R196. Independent paired stress history panel for one frozen R186 choice."""
import sys
from unittest.mock import patch
import stress_panel as paired
from common import REC, digest, write, read


SEEDS=tuple(range(73261801,73261811))
ROOT=REC/"simulation/stress_spaced"
CHOICE="winner_0.75_any"


def run(sha=None):
    with patch.object(paired,"SEEDS",SEEDS),patch.object(paired,"ROOT",ROOT):
        if not sha:
            if ROOT.exists():
                raise ValueError("Fresh generation directory only")
            sha=paired.materialize()
        print(sha,flush=True)
        paired.run(sha)
        record=ROOT/"verified.json"
        data=read(record)
        if {r["seed"] for r in data["datasets"]}!=set(SEEDS):
            raise ValueError("Unexpected challenge seeds")
        write(ROOT/"binding.json",dict(choice=CHOICE,generator=digest(paired.__file__),
            source=digest(__file__),verified=digest(record),job=data["job"],stage=ROOT.name))
        print("challenge",digest(ROOT/"binding.json"))


if __name__=="__main__":
    run(*sys.argv[1:])
