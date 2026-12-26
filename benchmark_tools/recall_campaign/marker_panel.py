"""R290. Independent developmental stress test of the unchanged masking fallback."""
import csv
import os
import sys
from unittest.mock import patch

from common import HERE,REC,digest,read,write

SIZES = {32:73262301,64:73262401}
CONDITIONS = ("turnover","divergent_turnover")
POLICY = ("partial_markers.py","partial_child.py","partial_challenge.py","stress_cli.py",
          "marker_topology.py","partial_review.py","sim_cli.py","R138_frozen.json",
          "R289b_summary.tsv","stress_panel.py","marker_panel.py","reserve_panel.py")


def lock():
    with (HERE/"R289b_summary.tsv").open() as stream:
        summary, = [r for r in csv.DictReader(stream,delimiter="\t") if r["stratum"]=="all"]
    if (int(summary["attempted"])!=165 or int(summary["rescue"])!=11 or
            any(int(summary[p+"_failures"])!=0 or float(summary[p+"_min_split_recall"])<.80
                for p in ("rescue","counterfactual"))):
        raise ValueError("Precondition failed")
    return {f:digest(HERE/f) for f in POLICY}


def design(taxa):
    start = SIZES[taxa]
    return REC/f"simulation/marker{taxa}",tuple(range(start,start+10))


def parameters(params,taxa):
    if taxa not in SIZES:
        raise ValueError("Unregistered taxon count")
    params["T"]["TOTAL_LINEAGES"] = str(taxa)
    params["G"].update(DUPLICATION="f:20",LOSS="f:16")
    return params


def verify(taxa,sha):
    root,seeds = design(taxa)
    target = root/"target.json"
    pin = read(target)
    if (digest(target)!=sha or pin["policy"]!=lock() or pin["taxa"]!=taxa or
            pin["record"]!=digest(root/"verified.json") or pin["manifest"]!=digest(root/"manifest.json")):
        raise ValueError("R290 lock changed")
    data = read(root/"verified.json")
    cases = data["datasets"]
    expected = {f"{k}_{i}" for i in seeds for k in CONDITIONS}
    if (data["manifest"]!=pin["manifest"] or len(data["history"])!=len(seeds) or
            len(cases)!=len(expected) or {r["parent"] for r in cases}!=expected):
        raise ValueError("Unexpected histories")
    for row in cases:
        truth = read(row["truth"])
        if (row["parent"]!=f"{row['condition']}_{row['seed']}" or
                digest(row["truth"])!=row["truth_sha256"] or
                len(truth.get("prepared_inputs",truth.get("inputs")))!=taxa):
            raise ValueError("Invalid tree input")
    return sorted(cases,key=lambda r:(r["seed"],CONDITIONS.index(r["condition"])))


def run(taxa,sha=None):
    import stress_panel as driver
    root,seeds = design(taxa)
    selection = lock()
    with patch.object(driver,"ROOT",root),patch.object(driver,"SEEDS",seeds),\
            patch.object(driver,"adjust",lambda pars:parameters(pars,taxa)):
        if not sha:
            if root.exists():
                raise ValueError("Need a fresh directory")
            sha = driver.materialize()
        print("manifest",sha,flush=True)
        driver.run(sha)
    if selection!=lock():
        raise ValueError("Policy changed during generation")
    write(root/"target.json",dict(job=os.environ["SLURM_JOB_ID"],policy=selection,taxa=taxa,
          manifest=sha,record=digest(root/"verified.json")))
    target = digest(root/"target.json")
    verify(taxa,target)
    print("target",taxa,target)


if __name__=="__main__":
    run(int(sys.argv[1]),*sys.argv[2:])
