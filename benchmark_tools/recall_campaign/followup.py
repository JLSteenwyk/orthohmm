"""Compare post-freeze research trials to the selected implementation and both controls."""
import argparse
from copy import deepcopy
from collections import defaultdict
from common import HERE
from checkpoints import CHECKPOINTS, compose
from other_reports import collect
from panel import rows, aggregate, load, ENDPOINTS
from report import baseline_panel, table
from screen_report import accept


def report(label, datasets, mode="phy", guard=None):
    collect(label, datasets, ["scores"])
    panel = baseline_panel()
    history = load()
    prior = compose(panel, CHECKPOINTS["R134-supported"])
    data = defaultdict(dict)
    name = {"phy":"OrthoHMM2-Phy","seq":"OrthoHMM2-Seq"}[mode]
    best = aggregate(prior)[name]
    for row in rows(HERE/f"{label}_scores.tsv"):
        if row["mode"]!=mode:
            raise ValueError("Wrong follow-up mode")
        trial, ep = row["experiment"],row["endpoint"]
        arm = data[trial]
        if ep in arm:
            raise ValueError("Repeated endpoint")
        arm[ep] = tuple(float(row[x]) for x in ("precision","recall","f1"))
        for k, i in zip(("precision","recall","f1"),range(3)):
            for prefix, base in (("",panel),("vs_selected_",prior)):
                if abs(arm[ep][i]-base[name][ep][i]-float(row[prefix+"delta_"+k]))>1e-14:
                    raise ValueError("Wrong contrast")
    out = []
    for code, values in data.items():
        missing = set(ENDPOINTS)-values.keys()
        if missing and not (mode=="phy" and datasets==["qfo"] and missing=={"OrthoBench","Three Kingdoms"}):
            raise ValueError("Missing predictions")
        candidate=deepcopy(prior)
        # A pair-only change cannot affect membership-based endpoints.
        candidate[name].update(values)
        metrics = aggregate(candidate)[name]
        passes = {tag:accept(x[name],candidate[name]) for tag,x in
                  (("control",panel),("historical",history),("selected",prior))}
        ok = all(r["precision_gate"] and r["f1_gate"] for r in passes.values())
        change = metrics["mean_F1"]-best["mean_F1"]
        out.append(dict(experiment=code,d_mean=change,point_gate=ok,advance=ok and change>=.002,
                   min_dp=passes["selected"]["min_dp"], min_df=passes["selected"]["min_df"],
                   failures=",".join(k for k in ENDPOINTS if candidate[name][k][0]<prior[name][k][0]) or "none",
                   **{k+"_P":r["precision_gate"] for k,r in passes.items()},**metrics))
    if guard:
        guard(out, data, prior[name])
    table(HERE/f"{label}_screen.tsv",out)
    print(label,len(out),sum(z["point_gate"] for z in out),sum(z["advance"] for z in out))
    for selected in (out,[v for v in out if v["point_gate"]]):
        if selected:
            choice = max(selected,key=lambda v:v["mean_F1"])
            print({k:choice[k] for k in ("experiment","mean_F1","d_mean","mean_rank","failures","min_dp","min_df")})


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("label")
    p.add_argument("--pairs-only",action="store_true")
    args = p.parse_args()
    report(args.label,["qfo"] if args.pairs_only else ["ob","three","qfo"])
