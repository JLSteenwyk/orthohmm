"""J009. Build whole-block alternatives without referring to evaluation labels."""
from dataclasses import dataclass
from itertools import product

import numpy as np

import ancestry_opt as opt
from ancestry_scopes import members
from witness_graph import LIMIT


SCOPES = ("base","linked")
POLICIES = tuple(product(SCOPES,opt.T,opt.B))


@dataclass
class Block:
    members: np.ndarray
    index: np.ndarray
    x: np.ndarray
    y: np.ndarray


def prepare(d,scope):
    labels,ok = d.scopes.choose(scope)
    x,y = d.tasks
    inside = d.domain(scope)
    keys = np.flatnonzero(inside)
    keys = keys[np.argsort(labels[x[keys]],kind="stable")]
    size = np.bincount(labels[x[keys]],minlength=len(ok))
    start = np.r_[0,size.cumsum()]
    blocks = []
    position = np.empty(len(d.sp),np.int32)
    for k,m in enumerate(members(labels)):
        if not ok[k]:
            continue
        position[m] = np.arange(len(m))
        sub = keys[start[k]:start[k+1]]
        a,b = position[x[sub]],position[y[sub]]
        counts = np.bincount(d.sp[m])
        if len(m)>LIMIT or (len(m)**2-int(counts@counts))!=2*len(sub):
            raise ValueError("Incomplete set of visible pairs in a proposed block")
        blocks.append(Block(m,sub,a,b))
    return blocks


@dataclass
class Proposal:
    group: np.ndarray
    events: np.ndarray
    replacements: int
    ambiguous: int
    large: int
    gain: float

    def called(self,prior):
        # -2 outside a replacement. -1 is a negative within it.
        return np.where(self.events==-2,prior,self.events>=0)


def propose(d,blocks,p,t,b):
    x,y = d.tasks
    weights = opt.affinity(p,d.called,t,b)
    group = d.group.copy()
    events = np.full(len(x),-2,np.int32)
    replacements = ambiguous = large = gain = 0
    for block in blocks:
        m,sub,a,c = block.members,block.index,block.x,block.y
        w = np.zeros((len(m),len(m)),np.int64)
        w[a,c] = w[c,a] = weights[sub]
        if d.mode=="seq":
            partition,unique = opt.sequence(w,d.sp[m])
            relation = np.where(partition[a]==partition[c],0,-1)
        elif d.mode=="phy":
            partition,links,unique,big = opt.phylogeny(w,d.sp[m],*d.guide)
            large+=big
            relation = links[a,c]
        else:
            raise ValueError("Unknown proposal mode")
        if not unique:
            ambiguous+=1
            continue
        prev = d.called[sub]
        new = relation>=0
        delta = int(weights[sub[new]].sum()-weights[sub[prev]].sum())
        if delta<=0:
            continue
        if np.array_equal(prev,new):
            raise ValueError("Positive gain without changed calls")
        group[m] = len(group)+m[partition]
        events[sub] = relation
        gain+=delta
        replacements+=1
    return Proposal(group,events,replacements,ambiguous,large,gain/opt.SCALE)


def policy_name(method,scope,t,b):
    return f"{method}_{scope}_t{round(100*t):02}_b{round(100*b):02}"


def generate(d,scores):
    # Save the complete decision record, not just predictions with nonzero gain.
    for scope in SCOPES:
        blocks = prepare(d,scope)
        for method,p in scores.items():
            for t,b in product(opt.T,opt.B):
                result = propose(d,blocks,p,t,b)
                name = policy_name(method,scope,t,b)
                tag = dict(policy=name,method=method,scope=scope,t=t,b=b,
                           blocks=len(blocks),replaced=result.replacements,ambiguous=result.ambiguous,
                           greedy_splits=result.large,gain=result.gain)
                yield tag,result
