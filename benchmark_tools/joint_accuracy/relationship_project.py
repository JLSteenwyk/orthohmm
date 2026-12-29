"""J038. Freeze all development assignments and verify control identities before readback."""
import argparse
from itertools import product

import numpy as np

from common import task_cpus,timed
from joint_evidence import base,code,finish,sources,verify
from report import table
import membership_moves as moves
import mixed_project as prior
import relationship_fit as fit
from relationship_fit import mix,cases,rel


assignment = moves.assignment
RATES = ((.2,.8),(.35,.65),(.5,.5))
METHODS = ("relational","combined","mean_relational","mean_combined")
CONTROL = "profile_cautious_g00"


def policies(mode):
    if mode not in cases.MODES:
        raise ValueError("Unknown mode")
    out = {}
    for method,(r,a),relocate in product((*METHODS,"profile"),RATES,(False,True)):
        if mode=="phy" and relocate:
            continue
        if method=="profile" and (not relocate or (r,a)!=RATES[0]):
            continue
        name = f'{method}_{round(r*100):02d}_{"move" if relocate else "plain"}'
        columns = cases.SETS[mode]["profile"]
        if method!="profile":
            columns+=rel.SETS[mode][method.removeprefix("mean_")]
        out[name] = dict(mode=mode,policy=name,scope="linked",method=method,r=r,a=a,t=(a+r)/2,
                         b=(a-r)/2,move=relocate,terms=columns)
    if len(out)!=(25 if mode=="seq" else 12):
        raise ValueError("Incomplete registered grid")
    return out


def method_scores(p,method,n):
    if method not in (*METHODS,"profile"):
        raise ValueError("Unknown relationship method")
    models = [method.removeprefix("mean_")]
    if method.startswith("mean_"):
        models.append("profile")
    for k in models:
        if p[k].shape!=(n,) or not np.all((p[k]>=0.)&(p[k]<=1.)):
            raise ValueError("Invalid fitted evidence")
    return p[models[0]] if len(models)==1 else (p[models[0]]+p["profile"])/2.


def project(d,blocks,scores,plan):
    p = method_scores(scores,plan["method"],len(d.called))
    args = d,blocks,p,plan["t"],plan["b"]
    if plan["move"]:
        return moves.propose(*args)
    return assignment.propose(*args),0,0


def control(mode):
    return dict(prior.risk.policies(mode)[CONTROL],move=False,terms=cases.SETS[mode]["profile"])


def plans(mode):
    return {CONTROL:control(mode),**policies(mode)}


def grid(d,scores):
    blocks = assignment.prepare(d,"linked")
    for plan in plans(d.mode).values():
        alt,steps,greedy = project(d,blocks,scores,plan)
        info = dict(key=d.key,view=d.view,mode=d.mode,policy=plan["policy"],
               method=plan["method"],scope="linked",r=plan["r"],a=plan["a"],t=plan["t"],
               b=plan["b"],move=plan["move"],terms=plan["terms"],blocks=len(blocks),
               replaced=alt.replacements,ambiguous=alt.ambiguous,greedy_splits=alt.large,
               gain=alt.gain,steps_prior=steps,steps_greedy=greedy)
        yield info,alt


def stream(dest,reference,d,scores):
    rows,groups,events = [],[],[]
    for info,alt in grid(d,scores):
        rows.append(info)
        groups.append(alt.group)
        events.append(alt.events)
    name = f"{d.key}-{d.view}.npz"
    with np.load(reference/name,allow_pickle=False) as old:
        idx = old["names"].tolist().index(CONTROL)
        if (rows[0]["policy"]!=CONTROL or not np.array_equal(old["groups"][idx],groups[0])
                or not np.array_equal(old["events"][idx],events[0])):
            raise ValueError("Different J024 predictions")
    np.savez_compressed(dest/name,names=np.array([x["policy"] for x in rows]),
                        groups=np.array(groups),events=np.array(events))
    return rows


def driver():
    return {**fit.driver(),**prior.driver(),**code(__file__,moves)}


def paths(root,mode):
    return (mix.paths(root,mode)+[root/f"J036-{mode}-{i}" for i in range(6)]
            +[root/f"J037-{mode}-{i}" for i in range(4)]+[root/f"J023-{mode}"])


def verify_scores(root,mode):
    mix.audit(root)
    prior.check(root/f"J023-{mode}",root,mode)
    for idx in range(4):
        fit.nest.folders(root,idx,mode)
    return mix.folds(root,mode),fit.folds(root,mode)


def check(folder,root,mode):
    m = verify(folder)
    if (m["source"]!=sources(paths(root,mode)) or m["driver"]!=driver()
            or m["mode"]!=mode or m["plans"]!=plans(mode)):
        raise ValueError("Sealed assignments or coverage changed")


def run(dest,mode):
    if task_cpus()!=1 or mode not in cases.MODES:
        raise ValueError("One CPU per projection")
    root = base()
    data = paths(root,mode)
    source,initial = sources(data),driver()
    dest.mkdir()
    clock,records = {},[]
    with timed(clock,"audit"):
        first,second = verify_scores(root,mode)
    for k in cases.KEYS:
        with timed(clock,k):
            for v in cases.views(k):
                d = cases.design(root,k,v,mode)
                scores = fit.scores(root,first,second,d)
                records.extend(stream(dest,data[-1],d,scores))
    if sources(data)!=source or driver()!=initial:
        raise ValueError("Projection source changed")
    table(dest/"decisions.tsv",records)
    finish(dest,clock,source,initial,mode=mode,plans=plans(mode))


if __name__=="__main__":
    args = argparse.ArgumentParser(description=__doc__)
    args.add_argument("output")
    args.add_argument("mode",choices=cases.MODES)
    cfg = args.parse_args()
    run(base()/cfg.output,cfg.mode)
