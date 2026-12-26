"""R265a. Freeze signed + spaced choice and generate new paired 24-taxon histories."""
import csv
import sys
from unittest.mock import patch
from common import HERE,REC,digest,read,write

ROOT = REC/"simulation/signed_stress"
SEEDS = tuple(range(73262201,73262211))
TAXA = 24
CHOICE = "bridge_strict_6_0.0"
SOURCES = ("R263_screen.tsv","R264_summary.tsv","R138_frozen.json","signed_copies.py",
    "screen_signed.py","signed_small.py","spaced_bridge.py","spaced_search.py",
    "simulate_spaced.py","backbone.py","copy_method.py","sim_cli.py","stress_panel.py")


def lock():
    return {p:digest(HERE/p) for p in SOURCES}


def selected(screen,stress):
    passing = {r["experiment"] for r in stress if r["advance"]=="True"}
    valid = [(-float(r["mean_F1"]),r["experiment"]) for r in screen if r["advance"]=="True"
             and r["experiment"] in passing]
    if not valid or len(valid)!=len(passing):
        raise ValueError("Failed preconditions")
    return min(valid)[1]


def sealed():
    with (HERE/"R263_screen.tsv").open() as first,(HERE/"R264_summary.tsv").open() as second:
        winner = selected(csv.DictReader(first,delimiter="\t"),csv.DictReader(second,delimiter="\t"))
    if winner!=CHOICE:
        raise ValueError("Changed study decision")
    return lock()


def adjust(params):
    params["T"]["TOTAL_LINEAGES"] = str(TAXA)
    params["G"].update(DUPLICATION="f:20",LOSS="f:16")
    return params


def checked(sha):
    if digest(ROOT/"target.json")!=sha:
        raise ValueError("Wrong binding")
    stamp = read(ROOT/"target.json")
    if (stamp["study"]!=digest(__file__) or stamp["files"]!=sealed() or stamp["rule"]!=CHOICE or
            stamp["record"]!=digest(ROOT/"verified.json")):
        raise ValueError("Unfrozen rule")
    info = read(ROOT/"verified.json")
    expected = {(k,s) for s in SEEDS for k in ("turnover","divergent_turnover")}
    if (len(info["datasets"])!=len(expected) or len(info["history"])!=len(SEEDS)
            or {(r["condition"],r["seed"]) for r in info["datasets"]}!=expected):
        raise ValueError("Incomplete history pairing")
    for r in info["datasets"]:
        if digest(r["truth"])!=r["truth_sha256"]:
            raise ValueError("Unverified reference")
        truth = read(r["truth"])
        if len(truth.get("prepared_inputs",truth.get("inputs")))!=TAXA:
            raise ValueError("Incorrect coverage")
    return info["datasets"]


def run(sha=None):
    import stress_panel as driver
    files = sealed()
    with patch.object(driver,"ROOT",ROOT),patch.object(driver,"SEEDS",SEEDS),patch.object(driver,"adjust",adjust):
        if not sha:
            if ROOT.exists():
                raise ValueError("Fresh directory required")
            sha = driver.materialize()
        print("manifest",sha,flush=True)
        driver.run(sha)
    if read(ROOT/"verified.json")["manifest"]!=sha or files!=sealed():
        raise ValueError("Inputs changed")
    write(ROOT/"target.json",dict(rule=CHOICE,files=files,study=digest(__file__),stage=ROOT.name,
                                 record=digest(ROOT/"verified.json")))
    sha = digest(ROOT/"target.json")
    checked(sha)
    print("target",sha,flush=True)


if __name__=="__main__":
    run(*sys.argv[1:])
