"""J023. Compare edits to unmodified R138; abstain on entire proposed histories."""
from math import fsum

import numpy as np
import ancestry_propose as rules


METHODS = ("mixed","profile","agreement")
REGIMES = dict(symmetric=(.5,.5),cautious=(.2,.8),preserve=(.05,.75),rescue=(.01,.55))
ORIGINAL = {"seq":(.35,.65),"phy":(.8,.8)}
GUARDS = (0.,.90,.98)


def policies(mode):
    plans = {}
    for method in METHODS:
        for label,(r,a) in dict(original=ORIGINAL[mode],**REGIMES).items():
            for g in GUARDS if label!="original" else (0.,):
                key = f"{method}_{label}_g{round(100*g):02}"
                plans[key] = dict(policy=key,mode=mode,method=method,scope="linked",regime=label,
                            eligible=label!="original",r=r,a=a,t=(a+r)/2,b=(a-r)/2,guard=g)
    return plans


def evidence(scores,prior,method):
    if method not in METHODS:
        raise ValueError("Unknown evidence")
    keys = METHODS[:2] if method=="agreement" else (method,)
    for k in keys:
        p = scores[k]
        if p.shape!=prior.shape or not np.isfinite(p).all() or np.any((p<0)|(p>1)):
            raise ValueError("Missing or invalid confidence")
    if method=="agreement":
        p,q = scores["mixed"],scores["profile"]
        return np.where(prior,np.maximum(p,q),np.minimum(p,q))
    return scores[method]


def reliable(added,dropped,g):
    if g not in GUARDS or not len(added)+len(dropped):
        raise ValueError("No registered test")
    if not g:
        return True
    if len(added) and (np.min(added)<.10 or fsum(added)/len(added)<g):
        return False
    if len(dropped) and (np.max(dropped)>.90 or 1.-fsum(dropped)/len(dropped)<g):
        return False
    return True


def project(d,blocks,candidate,p,plan):
    if not plan["guard"]:
        return candidate
    w = rules.opt.affinity(p,d.called,plan["t"],plan["b"])
    events = candidate.events.copy()
    group = candidate.group.copy()
    replaced = gain = 0
    for block in blocks:
        sub = block.index
        if events[sub[0]]==-2:
            continue
        new = events[sub]>=0
        before = d.called[sub]
        plus,minus = sub[new&~before],sub[before&~new]
        if not reliable(p[plus],p[minus],plan["guard"]):
            group[block.members] = d.group[block.members]
            events[sub] = -2
            continue
        delta = int(w[plus].sum()-w[minus].sum())
        if delta<=0:
            raise ValueError("Accepted edit with no favorable net affinity")
        gain+=delta
        replaced+=1
    return rules.Proposal(group,events,replaced,candidate.ambiguous,candidate.large,gain/rules.opt.SCALE)


def propose(d,blocks,scores,plan):
    if plan!=policies(d.mode)[plan["policy"]]:
        raise ValueError("Policy drift")
    p = evidence(scores,d.called,plan["method"])
    alt = rules.propose(d,blocks,p,plan["t"],plan["b"])
    return project(d,blocks,alt,p,plan)


def grid(d,scores):
    blocks = rules.prepare(d,"linked")
    last = None
    for record in policies(d.mode).values():
        key = record["method"],record["regime"]
        if key!=last:
            p = evidence(scores,d.called,record["method"])
            trial = rules.propose(d,blocks,p,record["t"],record["b"])
            last = key
        result = project(d,blocks,trial,p,record)
        counts = dict(blocks=len(blocks),initial=trial.replacements,replaced=result.replacements,
                rejected=trial.replacements-result.replacements,ambiguous=result.ambiguous,
                greedy_splits=result.large,gain=result.gain)
        yield dict(key=d.key,view=d.view,**record,**counts),result
