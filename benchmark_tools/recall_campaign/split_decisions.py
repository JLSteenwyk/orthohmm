"""Compare each Seq refinement to the frozen joint panel, not just the old release."""
from collections import defaultdict
import sys

from checkpoints import compose,CHECKPOINTS
from common import HERE
from panel import load,rows,ENDPOINTS,aggregate
from report import table,baseline_panel
from screen_report import accept


def report(run):
    name="OrthoHMM2-Seq"
    old=baseline_panel()
    baseline=compose(old,CHECKPOINTS["R134-supported"])
    original=aggregate(baseline)[name]
    trials=defaultdict(dict)
    history=load()
    for r in rows(HERE/(run+"_scores.tsv")):
        dest=trials[r["experiment"]]
        e=r["endpoint"]
        if r["mode"]!="seq" or e in dest:
            raise ValueError("Not a single sequence arm")
        dest[e]=r
    result=[]
    for label,records in trials.items():
        score={e:tuple(float(records[e][k]) for k in ("precision","recall","f1")) for e in ENDPOINTS}
        result_arm=aggregate({**baseline,name:score})[name]
        control=accept(old[name],score)
        prior=accept(baseline[name],score)
        hist=accept(history[name],score)
        gain=result_arm["mean_F1"]-original["mean_F1"]
        lost=sum(int(r["pruned_tp"]) for r in records.values())
        passes=(control["precision_gate"] and control["f1_gate"] and control["substantive"] and
                prior["precision_gate"] and prior["f1_gate"] and hist["precision_gate"] and hist["f1_gate"] and
                result_arm["mean_rank"]<aggregate(old)[name]["mean_rank"])
        if any(abs(float(records[e]["step_f"])-score[e][2]+baseline[name][e][2])>1e-14 for e in ENDPOINTS):
            raise ValueError("Unexpected coordinate baseline")
        result.append(dict(experiment=label,delta_mean=gain,point_gates=passes,no_tp_loss=lost==0,
            eligible=passes and not lost and gain>=.002,**result_arm,**prior))
    table(HERE/(run+"_decisions.tsv"),result)
    for key in ("eligible","no_tp_loss","point_gates","all"):
        tick=[r for r in result if r.get(key,True)]
        if tick:
            winner=max(tick,key=lambda r:r["delta_mean"])
            print(key,len(tick),winner["experiment"],winner["delta_mean"])
        else:
            print(key,0)


if __name__=="__main__":
    report(sys.argv[1])
