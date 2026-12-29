"""J054. Transfer of one nominated direction rule, stage by stage."""
from functools import partial
import sys

import lineage_replay as replay
from lineage_replay import transfer, load
from decision_transfer import paired_series
from joint_evidence import code


STUDY = "J054"
TRAINING = "D+U-lineage"
SELECTION = replay.choice.SELECTION
KEYS = {k:tuple(k+str(i) for i in range(n)) for k,n in (("L",8),("M",4),("N",8))}
forecast = partial(transfer.forecast, intervention=replay.intervention)
additional = partial(transfer.additional, sys.modules[__name__])


def driver():
    return {**replay.driver(), **code(__file__)}


def specification(key):
    if key not in KEYS.get(key[:1], ()):
        raise ValueError("Unregistered test")
    i = int(key[1:])
    if key[0] == "L":
        return dict(key=key,seed=291256001+i,taxa=19 if i<4 else 31,rate=.44 if i%2==0 else 1.06,
                    model="pmb" if i%4<2 else "lg",clustered=False)
    if key[0] == "M":
        a,b,start,model = 20,26,291257001,"lg"
    else:
        a,b,start,model = 21,29,291258001,"jtt"
    return dict(key=key,seed=start+i,taxa=a if i<len(KEYS[key[0]])//2 else b,model=model,
                rate=.45 if i%2==0 else .87,clustered=bool(i%4>=2))


if __name__ == "__main__":
    paired_series.execute(sys.modules[__name__])
