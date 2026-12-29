"""J046. Retain an entire revision or restore the original calls and roots."""
from itertools import product

import numpy as np

import ancestry_propose as assignment
import scope_evidence as evidence


CUTOFFS = (.60,.80,.90,.95,.98)


def policies(mode):
    if mode not in ("phy","seq"):
        raise ValueError("Invalid mode")
    grid = {}
    def add(name,model=None,cutoff=None,veto=False,consensus=None):
        grid[name] = dict(mode=mode,policy=name,model=model,cutoff=cutoff,veto=veto,consensus=consensus)
    add("unopposed",veto=True)
    for hi,_ in evidence.LEVELS:
        add(f"agree_{round(hi*100)}",consensus=hi)
    for weight,cut,veto in product(("equal","sqrt"),CUTOFFS,(False,True)):
        add(f'{weight}_{round(cut*100)}_{"veto" if veto else "plain"}',weight,cut,veto)
    return grid


def decide(ev,scores,plan):
    if plan!=policies(plan["mode"]).get(plan["policy"]):
        raise ValueError("Unregistered decision")
    ev.validate(plan["mode"])
    accept = np.ones(len(ev.blocks),bool)
    if plan["model"] is not None:
        p = scores[plan["model"]]
        if p.shape!=ev.blocks.shape or not ((p>=0)&(p<=1)).all():
            raise ValueError("Unmatched risk predictions")
        accept &= p>=plan["cutoff"]
    if plan["veto"]:
        accept &= ev.unopposed
    if plan["consensus"] is not None:
        accept &= ev.consensus[:,[hi for hi,_ in evidence.LEVELS].index(plan["consensus"])]
    return accept


def gains(d,blocks,proposal,p,plan,ev):
    w = assignment.opt.affinity(p,d.called,plan["t"],plan["b"])
    out = []
    for j in ev.blocks:
        idx = blocks[j].index
        out.append(int(w[idx[proposal.events[idx]>=0]].sum()-w[idx[d.called[idx]]].sum()))
    values = np.array(out,dtype=np.int64)
    if (np.any(values<=0) or values.sum()/assignment.opt.SCALE!=proposal.gain
            or len(values)!=proposal.replacements):
        raise ValueError("Nonpositive or unmatched proposal score")
    return values


def project(d,blocks,proposal,ev,values,accepted):
    if (accepted.shape!=ev.blocks.shape or values.shape!=accepted.shape or accepted.dtype!=bool
            or proposal.replacements!=len(accepted)):
        raise ValueError("Incomplete selection")
    group = d.group.copy()
    events = np.full_like(proposal.events,-2)
    for j in ev.blocks[accepted]:
        b = blocks[j]
        group[b.members] = proposal.group[b.members]
        events[b.index] = proposal.events[b.index]
    n = evidence.check.verify(d,blocks,group,events)
    if (n!=int(accepted.sum()) or
            np.sum((events!=-2)&((events>=0)!=d.called))!=ev.counts[accepted].sum()):
        raise ValueError("Edited scopes not retained intact")
    return assignment.Proposal(group,events,n,proposal.ambiguous,proposal.large,
                               values[accepted].sum()/assignment.opt.SCALE)
