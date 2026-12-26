"""R261. Vote on complete candidate outcomes, never choose a tree by benchmark performance."""
import os
import sys

import numpy as np

import marker_reconcile as marker
from marker_resample import LABELS,validate
from common import HERE,REC,digest,read,write,timed,equivalent
from reference import Dataset,contains
from screen_combine import cache
from screen_islands import controls
from scores import Outcome,group_stats,fragmentation
from report import table

LEVELS = (5,6,8)


def winners(votes,threshold):
    if (votes.shape[0]!=9 or threshold not in LEVELS or np.any(votes[0]!=0) or
            np.any(votes<0) or np.any(votes>np.arange(9)[:,None])):
        raise ValueError("Unrecognized outcome signatures")
    which = np.zeros(votes.shape[1],np.int8)
    for i in range(1,9):
        which[np.count_nonzero(votes[1:]==i,axis=0)>=threshold] = i
    return which


def combine(selected,can,states):
    n = len(can)
    out = np.full(n,-1,np.int32)
    keys = []
    decision = selected[can]
    for code in np.unique(selected):
        state = states[code]
        mask = decision==code
        out[mask] = state["base"][mask]
        raw = state["raw"]
        x,y = np.divmod(raw,n)
        if np.any(can[x]!=can[y]):
            raise ValueError("Mixed parents")
        keys.append(raw[mask[x]])
    calls = np.sort(np.concatenate(keys))
    if (np.any(out<0) or np.any(can[out]!=can) or np.any(np.diff(calls)<=0)
            or not np.array_equal(out[calls//n],out[calls%n])):
        raise ValueError("Invalid assembled assignment")
    return out,calls


def inside(control,states):
    candidates = []
    g,old = control["groups"],control["keys"]
    for state in states[1:]:
        raw = state["raw"]
        add = raw[~contains(old,raw)]
        x,y = np.divmod(add,len(g))
        candidates.append(add[g[x]==g[y]])
    return np.unique(np.concatenate(candidates),return_counts=True)


def variants(d,states,votes,model):
    original = states[0]
    ids,counts = inside(original,states)
    for cut in LEVELS:
        select = winners(votes,cut)
        base,raw = combine(select,d.can,states)
        groups,keys = marker.recover(d,model,base,raw)
        yield "family_"+str(cut),groups,keys,int(np.count_nonzero(select))
        add = ids[counts>=cut]
        extra = np.sort(np.r_[original["keys"],add])
        yield "within_"+str(cut),original["groups"],extra,len(np.unique(d.can[add//d.n]))


def evaluate(d,old,g,keys,spec):
    value = []
    stats = group_stats(g,d.sp)
    for r,(control,prior) in zip(d.refs,old,strict=True):
        result = Outcome(r,pairs=keys) if r.qfo else Outcome(r,groups=g)
        value.append(dict(mode="phy",endpoint=r.name,**spec,**stats,**fragmentation(r,g),
                          native=len(keys),**result.summary,**result.change(control),
                          **{"vs_selected_"+k:v for k,v in result.change(prior).items()}))
    return value


def load(d,parent):
    base = REC/f"results/{parent}-{d.name}"
    data = read(base/"verified.json")
    if (data["code"]!=digest(HERE/"marker_reconcile.py") or tuple(data["labels"])!=LABELS
            or data["source"]!=digest(REC/f"results/R259-{d.name}/verified.json")
            or digest(base/"votes.npy")!=data["files"]["votes.npy"]):
        raise ValueError("Unverified backbones")
    states = [cache(d,parent,k) for k in LABELS]
    votes = np.load(base/"votes.npy")
    original = cache(d,"R135","phy")
    if (not equivalent(original["groups"],states[0]["groups"])
            or not np.array_equal(original["keys"],states[0]["keys"])):
        raise ValueError("Incorrect reference")
    return states,votes,original


def run(name,dest):
    validate()
    dest.mkdir()
    clock = {}
    with timed(clock,"input"):
        d = marker.Input(name)
        model = marker.plan(d)
        states,votes,prior = load(d,"R260")
        scorer = Dataset(name)
        if d.ids!=scorer.ids or not np.array_equal(d.sp,scorer.sp):
            raise ValueError("Assignment and scoring universes differ")
        before = controls(scorer)[-1]["phy"]
        control = [Outcome(r,pairs=prior["keys"]) if r.qfo else Outcome(r,groups=prior["groups"])
                   for r in scorer.refs]
        old = list(zip(before,control,strict=True))
    with timed(clock,"sensitivity"):
        sensitivity = []
        for label,state in zip(LABELS,states,strict=True):
            sensitivity.extend(evaluate(scorer,old,state["groups"],state["keys"],dict(experiment=label)))
        table(dest/"sensitivity.tsv",sensitivity)
    with timed(clock,"rules"):
        results = []
        for label,g,calls,parents in variants(d,states,votes,model):
            print(label,parents,flush=True)
            spec = dict(experiment=label,parents=parents)
            results.extend(evaluate(scorer,old,g,calls,spec))
            np.savez_compressed(dest/(label+".npz"),groups=g,keys=calls)
        table(dest/"scores.tsv",results)
    validate()
    write(dest/"verified.json",dict(dataset=d.name,clock=clock,job=os.environ["SLURM_JOB_ID"],
          code=digest(__file__),parent=digest(REC/f"results/R260-{name}/verified.json"),
          files={f.name:digest(f) for f in dest.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
