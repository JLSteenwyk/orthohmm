"""J048: one fresh X/Y/Z series, with stricter paired robustness requirements."""
from statistics import mean
import sys

import paired_series
import scope_lock as lock
from scope_apply import forecast
from joint_evidence import code


STUDY = "J048"
TRAINING = "D+U-scope"
SELECTION = lock.replay.selection.SELECTION
KEYS = {k:tuple(k+str(i) for i in range(n)) for k,n in (("X",8),("Y",4),("Z",8))}
load = lock.load


def driver():
    return {**lock.driver(),**code(__file__)}


def specification(key):
    if key not in KEYS.get(key[:1],()):
        raise ValueError("Unregistered test")
    i = int(key[1:])
    if key[0]=="X":
        return dict(key=key,seed=291246001+i,taxa=20 if i<4 else 30,rate=.46 if i%2==0 else 1.04,
                    model="vt" if i%4<2 else "jtt",clustered=False)
    if key[0]=="Y":
        a,b,start,model = 21,27,291247001,"lg"
    else:
        a,b,start,model = 20,28,291248001,"jtt"
    return dict(key=key,seed=start+i,taxa=a if i<len(KEYS[key[0]])//2 else b,model=model,
                rate=.45 if i%2==0 else .87,clustered=bool(i%4>=2))


def additional(stage,rows,summary):
    keys = KEYS[stage]
    views = ("stress",) if stage=="X" else paired_series.gates.VIEWS
    if (len(rows)!=len(keys)*len(views) or {(r["key"],r["view"]) for r in rows}!={(k,v) for k in keys for v in views}
            or any(r["scale"]!=specification(r["key"])["rate"] for r in rows)):
        raise ValueError("Partial observations or changed rate")
    failed = [] if summary["reasons"]=="none" else summary["reasons"].split(",")
    for k in ("d_gene_p","d_gene_r","founder_d_precision","other_d_precision"):
        if mean(r[k] for r in rows)!=summary[k]:
            raise ValueError("Changed stratum mean")
        if summary[k]<0:
            failed.append(k)
    for k in ("d_precision","d_recall"):
        minimum = min(mean(r[k] for r in rows if r["scale"]==a) for a in {r["scale"] for r in rows})
        summary["min_rate_"+k] = minimum
        if minimum<0:
            failed.append("min_rate_"+k)
    if failed:
        summary.update(status="reject",reasons=",".join(dict.fromkeys(failed)))


if __name__=="__main__":
    paired_series.execute(sys.modules[__name__])
