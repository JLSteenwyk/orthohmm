"""R470..471. Check per-condition transfer before considering one nomination per mode."""
from collections import defaultdict
from statistics import mean

import spaced_report as prior
from common import HERE,REC,digest
from other_reports import collect
from panel import rows,load,ENDPOINTS
from partial_review import source
from report import table,baseline_panel
from screen_report import summarize


def gates(part):
    by = defaultdict(list)
    for r in part:
        by[r["stage"],r["condition"]].append(r)
    if len(by)!=14 or len(set(k[1] for k in by))!=7:
        raise ValueError("Unexpected conditions")
    activity = []
    for stage in ("dev","validation"):
        activity.append(sum(int(r["additions"]) for r in part if r["stage"]==stage))
    minima = {k:min(mean(float(v["d_"+k]) for v in block) for block in by.values())
              for k in ("precision","recall","f1")}
    return dict(dev_add=activity[0],validation_add=activity[1],
         min_P=minima["precision"],min_R=minima["recall"],min_F=minima["f1"],
         transfer=min(activity)>0 and min(minima.values())>=0)


def run():
    summarize("R470")
    collect("R471",["dev"],[])
    receipt, = rows(HERE/"R471_jobs.tsv")
    root = REC/"results/R471-dev"
    proof = source(root,receipt["sha256"])
    for row in rows(HERE/"R470_jobs.tsv"):
        meta = source(REC/("results/R470-"+row["dataset"]),row["sha256"])
        if proof["policy"]!=meta["policy"] or proof["screen"]!=meta["code"]:
            raise ValueError("Different rule")
    base = prior.compose(baseline_panel(),prior.CHECKPOINTS["R134-supported"])
    history = load()
    data,sims = defaultdict(dict),defaultdict(list)
    for r in rows(HERE/"R470_scores.tsv"):
        d = data[r["mode"],r["experiment"]]
        if r["endpoint"] in d:
            raise ValueError("Duplicate result")
        d[r["endpoint"]] = r
    for r in rows(root/"cases.tsv"):
        sims[r["mode"],r["experiment"]].append(r)
    if len(data)!=102 or data.keys()!=sims.keys():
        raise ValueError("Incomplete trial pairing")
    summaries,details = [],[]
    for row in rows(HERE/"R470_screen.tsv"):
        mode,code = row["mode"],row["experiment"]
        tool = "OrthoHMM2-"+mode.title()
        real = data[mode,code]
        sim = sims[mode,code]
        by,signature = defaultdict(list),set()
        for r in sim:
            by[r["stage"],r["condition"]].append(r)
            signature.add((r["stage"],r["condition"],r["seed"]))
        expected = 105 if mode=="seq" else 98
        if len(sim)!=expected or len(signature)!=expected or set(real)!=set(ENDPOINTS):
            raise ValueError("Incomplete panel")
        for (stage,condition),items in sorted(by.items()):
            details.append(dict(mode=mode,experiment=code,stage=stage,condition=condition,**prior.branch(items)))
        real_losses = []
        for e,v in real.items():
            for j,k in enumerate(("precision","recall","f1")):
                if abs(float(v[k])-base[tool][e][j]-float(v["vs_selected_delta_"+k]))>1.e-14:
                    raise ValueError("Wrong contrast")
                if k!="recall" and float(v[k])<max(base[tool][e][j],history[tool][e][j]):
                    real_losses.append(e+":"+k)
        delta = mean(float(v["vs_selected_delta_f1"]) for v in real.values())
        point = not real_losses and all(row[k]=="True" for k in ("precision_gate","f1_gate","historical_p"))
        check = gates(sim)
        passes = point and delta>=.002 and check["transfer"] and code not in prior_controls
        summaries.append(dict(mode=mode,experiment=code,point=point,d_mean=delta,
            real_losses=";".join(real_losses) or "none",**check,advance=passes,selected=False))
    for mode in ("seq","phy"):
        out = [v for v in summaries if v["mode"]==mode and v["experiment"] not in prior_controls]
        subset = [v for v in out if v["advance"]]
        print(mode,len(out),sum(v["point"] for v in out),
                sum(v["point"] and v["d_mean"]>=.002 for v in out),len(subset))
        if subset:
            chosen = min(subset,key=lambda v:(-v["d_mean"],-v["min_P"],v["experiment"]))
            chosen["selected"] = True
            print(chosen)
    table(HERE/"R470_decisions.tsv",summaries)
    table(HERE/"R471_conditions.tsv",details)


prior_controls = {"dominant_0.5_any","winner_0.75_any","dual_0.75_any"}


if __name__=="__main__":
    run()
