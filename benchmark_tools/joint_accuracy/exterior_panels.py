"""J059. Prospective F, G and I series for one Seq intervention."""
from functools import partial
import sys

import exterior_replay as replay
from exterior_replay import transfer, load
from decision_transfer import paired_series
from joint_evidence import code


STUDY = "J059"
TRAINING = "D+U-exterior"
SELECTION = replay.choice.SELECTION
KEYS = {k:tuple(k+str(i) for i in range(n)) for k,n in (("F",8),("G",4),("I",8))}
forecast = partial(transfer.forecast,intervention=replay.intervention)
additional = partial(transfer.additional,sys.modules[__name__])


def driver():
    return {**replay.driver(), **code(__file__)}


def specification(key):
    if key not in KEYS.get(key[:1],()):
        raise ValueError("Unregistered test")
    i = int(key[1:])
    if key[0]=="F":
        return dict(key=key,seed=291266001+i,taxa=20 if i<4 else 29,rate=.43 if i%2==0 else 1.05,
                    model="vt" if i%4<2 else "lg",clustered=False)
    if key[0]=="G":
        a,b,start,model = 21,28,291267001,"lg"
    else:
        a,b,start,model = 19,30,291268001,"jtt"
    return dict(key=key,seed=start+i,taxa=a if i<len(KEYS[key[0]])//2 else b,model=model,
                rate=.45 if i%2==0 else .87,clustered=bool(i%4>=2))


if __name__=="__main__":
    paired_series.execute(sys.modules[__name__])
