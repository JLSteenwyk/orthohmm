"""R251. Paired larger species samples, with the issued W/P policies fixed."""
import sys
from unittest.mock import patch

from common import HERE,REC,digest,read,write

ROOT = REC/"simulation/copy_challenge"
SEEDS = tuple(range(73262101,73262111))
TAXA = 52
W = "global_ok_H_paired"
P = "either_seq_disjoint_margin"
METHOD = ("R245p_scores.tsv","R245p_screen.tsv","R138_frozen.json",
          "profile_bank.py","profile_nominate.py","profile_columns.c","profile_columns.py",
          "profile_window.py","profile_link.py","flow_shards.py","flow_parts.py",
          "flow_intact.py","flow_trees.py","flow_score.py","flow_compatibility.py",
          "flow_witness.py","screen_flow_witness.py","joint_witness.py","simulate_consensus.py")


def lock():
    return {key:digest(HERE/key) for key in METHOD}


def adjust(params):
    params["T"]["TOTAL_LINEAGES"] = str(TAXA)
    params["G"].update(DUPLICATION="f:20",LOSS="f:16")
    return params


def run(sha=None):
    import stress_panel as driver
    selection = lock()
    with patch.object(driver,"ROOT",ROOT),patch.object(driver,"SEEDS",SEEDS),patch.object(driver,"adjust",adjust):
        if not sha:
            if ROOT.exists():
                raise ValueError("Need a fresh directory")
            sha = driver.materialize()
        print("manifest",sha,flush=True)
        driver.run(sha)
        data = read(ROOT/"verified.json")
        if (data["manifest"]!=sha or {r["seed"] for r in data["datasets"]}!=set(SEEDS)
                or len(data["history"])!=len(SEEDS)):
            raise ValueError("Unexpected histories")
        for row in data["datasets"]:
            truth = read(row["truth"])
            if len(truth.get("prepared_inputs",truth.get("inputs")))!=TAXA:
                raise ValueError("Wrong taxon count")
    if selection!=lock():
        raise ValueError("Policy changed")
    write(ROOT/"target.json",dict(policy=selection,W=W,P=P,order="WP",stage=ROOT.name,
         driver=digest(driver.__file__),generator=digest(__file__),record=digest(ROOT/"verified.json")))
    print("target",digest(ROOT/"target.json"))


if __name__=="__main__":
    run(*sys.argv[1:])
