"""J040. The J039 choices have their own unopened studies, never T, V or H."""
from statistics import mean
import sys

import paired_series
import relation_replay as replay
from relation_replay import lock
from relation_apply import forecast
from joint_evidence import code,sources,verify


STUDY = "J040"
TRAINING = "D+U-nested"
SELECTION = lock.SELECTION
KEYS = {k:tuple(k+str(i) for i in range(n)) for k,n in (("W",8),("B",4),("C",8))}


def driver():
    return {**replay.driver(),**code(__file__)}


def specification(key):
    if key not in KEYS.get(key[:1],()):
        raise ValueError("Unregistered history")
    i = int(key[1:])
    if key[0]=="W":
        return dict(key=key,seed=291236001+i,taxa=21 if i<4 else 31,
                    model="lg" if i%4<2 else "pmb",rate=.42 if i%2==0 else 1.08,clustered=False)
    if key[0]=="B":
        first,second,seed,model = 22,26,291237001,"lg"
    else:
        first,second,seed,model = 19,29,291238001,"jtt"
    return dict(key=key,seed=seed+i,taxa=first if i<len(KEYS[key[0]])//2 else second,model=model,
                rate=.45 if i%2==0 else .87,clustered=bool(i%4>=2))


def load(root,mode):
    settings = lock.load(root,mode)
    folder = root/f"J039-replay-{mode}"
    evidence = verify(folder)
    if (evidence["driver"]!=replay.driver() or evidence["source"]!=sources(replay.paths(root,mode))
            or evidence["choice"]!=settings[0]):
        raise ValueError("Held development predictions not verified")
    return settings,[folder,root/f"J039-lock-{mode}",root/f"J024-lock-{mode}"]


def additional(stage,rows,summary):
    if stage!="W":
        return
    seq = rows[0]["mode"]=="seq"
    metric = "d_recall" if seq else "other_d_precision"
    focus = [r[metric] for r in rows if not seq or r["scale"]==.42]
    if len(focus)!=(4 if seq else 8):
        raise ValueError("Incomplete prespecified stress stratum")
    held = [mean(focus[:i]+focus[i+1:]) for i in range(len(focus))]
    summary.update(risk_metric=metric,risk_mean=mean(focus),risk_min_omit=min(held),risk_max_omit=max(held))
    if mean(focus)<0 and max(held)<0:
        add = ("slow_seq_recall" if seq else "other_phy_precision")+"_repeated"
        summary["status"] = "reject"
        summary["reasons"] = add if summary["reasons"]=="none" else summary["reasons"]+","+add


if __name__=="__main__":
    paired_series.execute(sys.modules[__name__])
