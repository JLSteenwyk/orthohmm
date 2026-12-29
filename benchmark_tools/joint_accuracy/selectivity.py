"""J041. Diagnose the indivisibility, conflict and selectivity of J039 edits."""
import argparse
from collections import defaultdict

import numpy as np

import relation_replay as replay
from relation_replay import cases,project,fit,changes,lock
from common import timed,task_cpus
from joint_evidence import base,code,finish,sources,verify
from joint_scores import tab
from report import table


FIELDS = ("added_tp","added_fp","lost_tp","removed_fp")
EXTRA = ("recent_added","ancient_added","unrelated_added")


def combine(old,new):
    """Minimal joint components of the two partitions, not pairwise truth."""
    if len(new)!=len(old) or not len(old):
        raise ValueError("Incompatible memberships")
    parents = np.arange(len(old),dtype=np.int32)
    for groups in (old,new):
        leaders = {}
        for i,a in enumerate(groups):
            project.assignment.opt._join(parents,i,leaders.setdefault(a,i))
    project.assignment.opt._tidy(parents)
    return parents


def categories(prior,p,q):
    # Higher is stronger support for the proposed change, in both directions.
    u = np.where(prior,1-p,p)
    v = np.where(prior,1-q,q)
    extreme = np.where(prior,(p>=.95)|(q>=.95),(p<=.05)|(q<=.05))
    return np.select([extreme,(u<.5)&(v<.5),u<.5,v<.5],
                     ["strong_opposition","both_oppose","profile_opposes","second_opposes"],
                     default="neither_opposes")


def movement(active,old,truth,founder,same):
    add = active&~old
    drop = active&old
    counts = [int(w.sum()) for w in (add&truth,add&~truth,drop&truth,drop&~truth,
        add&~truth&founder,add&~truth&~founder&same,add&~truth&~same)]
    if sum(counts[4:])!=counts[1] or not sum(counts):
        raise ValueError("Incomplete change accounting")
    return dict(zip(FIELDS+EXTRA,counts))


def buckets(counts):
    at,af,lt,rf = (counts[k] for k in FIELDS)
    if not af and not lt:
        return "clean"
    if at>=lt and rf>=af:
        return "nonworse_with_swaps"
    if at<lt and rf<af:
        return "worse_both"
    return "loses_tp" if at<lt else "gains_fp"


def diagnose(obs,old,new,events,p,q):
    d = obs.design
    x,y = d.tasks
    active = (events!=-2)&((events>=0)!=d.called)
    truth = changes.member(d.code(),obs.truth)
    loc = np.array([obs.case.origins[g][0] for g in obs.names])
    same = loc[x]==loc[y]
    direction = categories(d.called,p,q)
    groups = {"support":direction,"event":cases.ancestry.strata(d),
              "prior":np.where(old[x]==old[y],"within","between")}
    result = []
    def record(mask,kind,level):
        counts = movement(mask,d.called,truth,obs.founder,same)
        result.append(dict(key=d.key,view=d.view,panel=d.key[0],mode=d.mode,rate=obs.rates["rate"],
                           kind=kind,level=level,**counts))
    if not active.any():
        return []
    for name,labels in groups.items():
        for level in np.unique(labels[active]):
            record(active&(labels==level),name,level)
    for kind,label in (("scope",d.scopes.wide),("part",combine(old,new))):
        if not np.array_equal(label[x[active]],label[y[active]]):
            raise ValueError("A change crosses components")
        for g in np.unique(label[x[active]]):
            mask = active&(label[x]==g)
            counts = movement(mask,d.called,truth,obs.founder,same)
            record(mask,kind,buckets(counts))
            if kind=="scope":
                record(mask,"veto","conflict" if "strong_opposition" in direction[mask] else "no_conflict")
    return result


def checked(rows,expected):
    for kind in ("scope","part","veto","support","event","prior"):
        for k in FIELDS:
            if sum(r[k] for r in rows if r["kind"]==kind)!=int(expected[k]):
                raise ValueError("Unreconciled changes")


def aggregate(rows):
    data = defaultdict(lambda:dict.fromkeys(("rows",*FIELDS,*EXTRA),0))
    for b in rows:
        key = (b["mode"],b["panel"],b["rate"],b["kind"],b["level"])
        z = data[key]
        z["rows"]+=1
        for k in FIELDS+EXTRA:
            z[k]+=b[k]
    return [dict(mode=m,panel=panel,rate=r,kind=k,level=v,**x) for (m,panel,r,k,v),x in sorted(data.items())]


def driver():
    return {**replay.driver(),**code(__file__)}


def run(dest,mode):
    if task_cpus()!=1:
        raise ValueError("One CPU per diagnostic")
    root = base()
    folder = root/f"J039-replay-{mode}"
    files = replay.paths(root,mode)+[folder]
    source,initial = sources(files),driver()
    plan = lock.decision(root,mode)
    m = verify(folder)
    if (m["driver"]!=replay.driver() or m["choice"]!=plan or
            m["source"]!=sources(replay.paths(root,mode))):
        raise ValueError("Invalid replay")
    first,second = project.verify_scores(root,mode)
    results = root/f"J039-{mode}/R138_histories.tsv"
    totals = changes.registry.unique([r for r in tab(results) if r["policy"]==plan["policy"]],("key","view"))
    dest.mkdir()
    clock,rows = {},[]
    for key in cases.KEYS:
        with timed(clock,key):
            for obs in cases.observed(root,key,mode):
                d = obs.design
                scores = fit.scores(root,first,second,d)
                with np.load(root/f"J038-{mode}/{key}-{d.view}.npz",allow_pickle=False) as f:
                    idx = f["names"].tolist().index(plan["policy"])
                    new,events = f["groups"][idx],f["events"][idx]
                entries = diagnose(obs,d.group,new,events,scores["profile"],scores[replay.app.method(plan)])
                checked(entries,totals.pop((key,d.view)))
                rows.extend(entries)
    if totals or source!=sources(files) or initial!=driver():
        raise ValueError("Changed development inputs")
    table(dest/"detail.tsv",rows)
    table(dest/"limits.tsv",aggregate(rows))
    finish(dest,clock,source,initial,mode=mode,choice=plan)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output")
    parser.add_argument("mode",choices=cases.MODES)
    args = parser.parse_args()
    run(base()/args.output,args.mode)
