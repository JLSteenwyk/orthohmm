"""Assemble verified, complete five-endpoint screens without replacing the control."""
import argparse
from collections import defaultdict
from copy import deepcopy
import re

from common import REC, HERE, digest, read
from panel import rows, ENDPOINTS, aggregate, load
from report import baseline_panel, table


def cost(path):
    job = read(path)["job"]
    log, = (REC / "logs").glob(f"*-{job}.log")
    text = log.read_text()
    if ("Command terminated by signal" in text or
            re.findall(r"Exit status: (\d+)", text) != ["0"]):
        raise ValueError("Failed run or no resource information")
    value = lambda pattern: re.search(pattern, text).group(1)
    wall = sum(float(t)*60**i for i,t in enumerate(reversed(value(r"Elapsed .*?: ([0-9.:]+)").split(":"))))
    cpu = sum(float(value(key + r" time \(seconds\): ([0-9.]+)")) for key in ("User", "System"))
    return dict(job=job, job_wall_s=wall, job_cpu_s=round(cpu, 4),
                job_max_process_kib=value(r"resident set size \(kbytes\): (\d+)"), sha256=digest(path))


def accept(baseline, cand):
    p, r, f = zip(*[(cand[k][0]-baseline[k][0], cand[k][1]-baseline[k][1],
                     cand[k][2]-baseline[k][2]) for k in ENDPOINTS])
    return dict(precision_gate=min(p) >= 0, f1_gate=min(f) >= 0, min_dp=min(p), min_df=min(f),
                substantive=sum(v>=.02 for v in r)>=2 and max(r[:3])>=.02)


def summarize(run):
    history, baseline = load(), baseline_panel()
    data, stats, ledger = defaultdict(dict), [], []
    for d in ("ob","three","qfo"):
        path = REC / f"results/{run}-{d}"
        source = path / "scores.tsv"
        receipt = path / "verified.json"
        if read(receipt)["files"][source.name] != digest(source):
            raise ValueError("Changed scores")
        ledger.append(dict(run=run, dataset=d, **cost(receipt)))
        for row in rows(source):
            key = (row["mode"], row["endpoint"])
            experiment = row["experiment"]
            if key in data[experiment]:
                raise ValueError("Duplicate trial-arm-endpoint")
            data[experiment][key] = row
    raw = []
    for exp, trials in data.items():
        panel = deepcopy(baseline)
        modes = sorted(set(m for m,_ in trials))
        for m in modes:
            name = "OrthoHMM2-" + m.title()
            for e in ENDPOINTS:
                row = trials[m,e]
                values = tuple(float(row[k]) for k in ("precision","recall","f1"))
                if any(abs(y-x-float(row["delta_"+k]))>1e-14
                       for k, x, y in zip(("precision","recall","f1"),baseline[name][e],values)):
                    raise AssertionError("Wrong baseline")
                panel[name][e] = values
        agg = aggregate(panel)
        for m in modes:
            name = "OrthoHMM2-" + m.title()
            a = agg[name]
            flags = accept(baseline[name], panel[name])
            stats.append(dict(run=run, experiment=exp, mode=m,
                **{k:a[k] for k in ("mean_F1","mean_rank","primary_mean_F1","dataset_balanced_F1",
                                    "primary_joint_frontier")}, **flags,
                historical_p=accept(history[name], panel[name])["precision_gate"]))
            for e in ENDPOINTS:
                raw.append(dict(run=run, **trials[m,e], rank=a[e+"_rank"], frontier=a[e+"_PR_frontier"]))
    for name, items in (("scores",raw),("screen",stats),("jobs",ledger)):
        table(HERE / f"{run}_{name}.tsv", items)
    for mode in ("seq", "phy"):
        viable = [s for s in stats if s["precision_gate"] and s["f1_gate"] and s["mode"]==mode]
        if viable:
            print(len(viable), "clear point gates; top", max(viable, key=lambda s:s["mean_F1"]))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("run")
    args = p.parse_args()
    summarize(args.run)
