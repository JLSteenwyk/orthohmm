"""R185-187: summarize only complete panels; keep exposures and failure denominators explicit."""
import argparse
from collections import defaultdict
from statistics import mean

from checkpoints import CHECKPOINTS,compose
from common import HERE, REC, digest, read
from other_reports import collect
from panel import ENDPOINTS, aggregate, rows
from report import table, baseline_panel
from screen_report import summarize


def branch(part):
    precision=[float(v["d_precision"]) for v in part]
    returned=sum(int(v["d_tp"]) for v in part)
    errors=sum(int(v["d_fp"]) for v in part)
    if returned+errors!=sum(int(v["additions"]) for v in part) or any(
            int(v["d_tp"])<0 or int(v["d_fp"])<0 for v in part):
        raise ValueError("Inconsistent new calls")
    return dict(cases=len(part),lower_precision=sum(x<0 for x in precision),
                tp_added=returned,fp_added=errors,marginal=returned/(returned+errors) if returned+errors else None,
                **{k:mean(float(v[k]) for v in part)
                   for k in ("precision","recall","f1","d_precision","d_recall","d_f1")})


def simulation(label):
    collect(label,["dev"],[])
    base=REC/f"results/{label}-dev"
    if read(base/"verified.json")["files"]["cases.tsv"]!=digest(base/"cases.tsv"):
        raise ValueError("Altered simulation calls")
    segments=defaultdict(list)
    groups=defaultdict(list)
    for r in rows(base/"cases.tsv"):
        key=(r["experiment"],r["mode"],r["stage"])
        groups[key].append(r)
        segments[(*key,r["condition"])].append(r)
    if len(segments)!=36*2*2*7:
        raise ValueError("Missing condition")
    raw=[]
    for (arm,mode,stage,cond),part in segments.items():
        if len({v["seed"] for v in part})!=len(part):
            raise ValueError("Duplicate case")
        raw.append(dict(experiment=arm,mode=mode,stage=stage,condition=cond,**branch(part)))
    summary=[]
    for (arm,mode,stage),part in groups.items():
        expected={("dev","seq"):70,("dev","phy"):67,("validation","seq"):35,("validation","phy"):31}
        if len(part)!=expected[stage,mode]:
            raise ValueError("Incomplete test")
        sel=[r for r in raw if (r["experiment"],r["mode"],r["stage"])==(arm,mode,stage)]
        lowest=min(r["d_f1"] for r in sel)
        counts=branch(part)
        negative=sum(r["d_precision"]<0 for r in sel)
        summary.append(dict(experiment=arm,mode=mode,stage=stage,**counts,
                       min_condition_df=lowest,lower_p_conditions=negative,
                       point_gate=counts["d_precision"]>=0 and counts["tp_added"]>0 and lowest>=-.005))
    table(HERE/f"{label}_conditions.tsv",raw)
    table(HERE/f"{label}_summary.tsv",summary)
    return summary


def search(label):
    datasets=["ob","three","qfo"]
    collect(label,datasets,["search"])
    totals=[]
    for d in datasets:
        src=REC/f"results/{label}-{d}"
        receipt=read(src/"verified.json")
        import numpy as np
        if digest(src/"hits.npz")!=receipt["files"]["hits.npz"]:
            raise ValueError("Changed search cache")
        hits=np.load(src/"hits.npz")
        primary,second,new=(int((hits["old"]==k).sum()) for k in (1,2,0))
        data=list(rows(src/"search.tsv"))
        fields={k:sum(int(x[k]) for x in data) for k in ("queries","scored","significant")}
        if fields["significant"]!=primary+second+new or len(data)!=len({x["taxon"] for x in data}):
            raise ValueError("Inconsistent coverage")
        totals.append(dict(dataset=d,proteomes=len(data),**fields,primary=primary,secondary=second,
                           novel=new,ranking_s=sum(float(x["rank_s"]) for x in data),
                           search_s=receipt["clock"]["search"]["wall_s"],kernel=receipt["kernel"]))
    table(HERE/f"{label}_summary.tsv",totals)


def decision(label,sim):
    collect(label,["ob","three","qfo"],["upper"])
    summarize(label)
    previous=compose(baseline_panel(),CHECKPOINTS["R134-supported"])
    stats=aggregate(previous)
    benchmarks=defaultdict(dict)
    for v in rows(HERE/f"{label}_scores.tsv"):
        arm=v["experiment"],v["mode"]
        name="OrthoHMM2-"+v["mode"].title()
        for k,old in zip(("precision","recall","f1"),previous[name][v["endpoint"]]):
            if abs(float(v[k])-old-float(v["vs_selected_delta_"+k]))>1e-14:
                raise ValueError("Incorrect contrast")
        benchmarks[arm][v["endpoint"]]=v
    decisions=[]
    for row in rows(HERE/f"{label}_screen.tsv"):
        arm,mode=row["experiment"],row["mode"]
        name="OrthoHMM2-"+mode.title()
        base=benchmarks[arm,mode]
        data=[base[k] for k in ENDPOINTS]
        if len(data)!=5:
            raise ValueError("Incomplete arm")
        costly=float(row["mean_F1"])-stats[name]["mean_F1"]
        controls=all(row[k]=="True" for k in ("precision_gate","f1_gate","historical_p"))
        lower=[r["endpoint"] for r in data if float(r["vs_selected_delta_precision"])<0]
        panel=controls and not lower and min(float(v["vs_selected_delta_f1"]) for v in data)>=0
        slices=[r for r in sim if r["experiment"]==arm and r["mode"]==mode]
        if len(slices)!=2:
            raise ValueError("Unpaired panel")
        simulation_gate=all(r["point_gate"] for r in slices)
        decisions.append(dict(experiment=arm,mode=mode,mean_F1=float(row["mean_F1"]),mean_rank=row["mean_rank"],
               d_mean=costly,panel=panel,lower_p=";".join(lower) or "none",sim_gate=simulation_gate,
               advance_to_review=panel and simulation_gate and costly>=.002,
               **{r["stage"]+"_dp":r["d_precision"] for r in slices},
               **{r["endpoint"]+"_df":r["vs_selected_delta_f1"] for r in data}))
    table(HERE/f"{label}_decisions.tsv",decisions)


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--simulation-only",action="store_true")
    data=simulation("R187c")
    if not parser.parse_args().simulation_only:
        search("R185")
        decision("R186",data)
