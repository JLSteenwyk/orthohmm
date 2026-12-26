"""R326/327. Reconcile independent real-data checks with the tested gather build."""
from common import HERE, REC, digest, read
from coverage_audit import audit
from report import table
from screen_report import cost
from sim_cli import identity

JOBS = (("r326unit", 107933, "unit"),
        ("r326int", 107934, "unit_integration"),
        ("r326py", 107935, "unit_integration_plus_nojit"))
BUILD = "gather01"


def validate():
    before, after = (identity(REC/name) for name in ("weight01", BUILD))
    changed = {k for k in before.keys() | after.keys() if before.get(k) != after.get(k)}
    changed.discard("search/csrc/hmm_viterbi_cuda.so")  # optional; CPU only
    if changed != {"search/secondary.py"}:
        raise ValueError(("Unexpected implementation changes", changed))
    for run, job, _ in JOBS:
        log = (REC/f"logs/{run}-{job}.log").read_text()
        if "Exit status: 0\n" not in log or " passed," not in log:
            raise ValueError(("Missing test results", run))
    audit(dict(build=BUILD, files=after), "R326", JOBS)


def verify(dataset):
    path = REC/f"results/R327-{dataset}/verified.json"
    data = read(path)
    ref = read(REC/f"results/R100b-{dataset}/verified.json")
    if (data["script"] != digest(HERE/"check_missing.py") or data["fallback"]
            or data["source"] != digest(REC/f"results/R053-{dataset}/verified.json")):
        raise ValueError("Unexpected procedure or reference")
    for name, h in data["app"].items():
        if h != digest(REC/BUILD/"orthohmm/search"/name):
            raise ValueError(("Untested build", name))
    keys = ("dataset", "tested", "n", "new", "source")
    if any(data[k] != ref[k] for k in keys) or data["dataset"] != dataset:
        raise ValueError("Hit counts or inputs disagree")
    return (dict(run="R327", dataset=dataset, **cost(path)),
            dict(dataset=dataset, cpu_budget=data["cpus"], tested=data["tested"],
                 hits=data["n"], novel=data["new"], exact_scores=True,
                 search_wall_s=data["clock"]["search"]["wall_s"],
                 script=data["script"], source=data["source"], secondary=data["app"]["secondary.py"]))


if __name__ == "__main__":
    validate()
    jobs, results = zip(*(verify(d) for d in ("ob", "three", "qfo")))
    table(HERE/"R327_jobs.tsv", jobs)
    table(HERE/"R327_identity.tsv", results)
