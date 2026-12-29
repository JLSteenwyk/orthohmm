"""J046. Independent replay of held evidence and sealed structured projections."""
import argparse
import numpy as np

from common import task_cpus,timed
from joint_evidence import base,code,finish,sources,verify
from report import table
import scope_fit as fit
from scope_fit import evidence,ex,mix,inner,cases
import scope_gate as gate


def paths(root,mode):
    return [*ex.selected.paths(root,mode),root/f"J039-replay-{mode}",
            *[inner.folder(root,t,j,mode) for j in range(4) for t in ("J044","J045")]]


def driver():
    return {**fit.driver(),**code(__file__,gate)}


def routing(root,mode):
    first,second = ex.project.verify_scores(root,mode)
    lookup = {}
    for i in range(4):
        folder = fit.confirm(root,i,mode)
        path = inner.folder(root,"J044",i,mode)
        for k in mix.partition(i)[1]:
            if k in lookup:
                raise ValueError("Multiple test assignments")
            lookup[k] = (first[k],second[k]),path,folder
    if set(lookup)!=set(cases.KEYS):
        raise ValueError("Incomplete test assignments")
    return lookup


def estimates(d,ev,folder):
    out = {}
    for name in fit.WEIGHTS:
        f = mix.score_file(folder,d.key,d.view,name)
        p = ex.nest.read(f,len(ev.blocks))
        with np.load(folder/(name+".npz"),allow_pickle=False) as model:
            if not np.array_equal(fit.tables.score(dict(model),ev.features,len(evidence.FIELDS[d.mode])),p):
                raise ValueError("Held scores changed")
        out[name] = p
    return out


def build(d,route,plan):
    stages,prior,folder = route
    blocks,scores,proposal,ev = ex.ballot(d,stages,plan)
    previous,g,e = ex.sample(prior,d.key,d.view,d.mode)
    if (not np.array_equal(g,proposal.group) or not np.array_equal(e,proposal.events)
            or any(not np.array_equal(v,vars(previous)[k]) for k,v in vars(ev).items())):
        raise ValueError("Proposal or evidence changed")
    p = ex.project.method_scores(scores,plan["method"],len(d.called))
    gain = gate.gains(d,blocks,proposal,p,plan,ev)
    return blocks,proposal,ev,gain,estimates(d,ev,folder)


def emit(dest,d,route,plan):
    blocks,proposal,ev,gain,scores = build(d,route,plan)
    rows,groups,events,accepted = [],[],[],[]
    for key,policy in gate.policies(d.mode).items():
        keep = gate.decide(ev,scores,policy)
        alt = gate.project(d,blocks,proposal,ev,gain,keep)
        refs = {k:plan[k] for k in ("method","scope","t","b")}
        rows.append(dict(key=d.key,view=d.view,mode=d.mode,policy=key,**refs,initial=proposal.replacements,
                         replaced=alt.replacements,rejected=int((~keep).sum()),changed=int(ev.counts[keep].sum()),
                         gain=alt.gain))
        groups.append(alt.group)
        events.append(alt.events)
        accepted.append(keep)
    np.savez_compressed(ex.filename(dest,d.key,d.view),names=np.array([r["policy"] for r in rows]),
          groups=np.stack(groups),events=np.stack(events),blocks=ev.blocks,accept=np.stack(accepted))
    return rows


def spec(root,mode):
    return dict(mode=mode,base=ex.lock.decision(root,mode),decisions=gate.policies(mode))


def audit(root,mode):
    path = root/f"J046-{mode}"
    receipt = verify(path)
    if (receipt["source"]!=sources(paths(root,mode)) or receipt["driver"]!=driver()
            or receipt["settings"]!=spec(root,mode)):
        raise ValueError("Decision receipt changed")
    return path


def run(mode):
    if task_cpus()!=1:
        raise ValueError("One CPU per projection")
    root = base()
    folders = paths(root,mode)
    initial,src,meta = driver(),sources(folders),spec(root,mode)
    dest = root/f"J046-{mode}"
    dest.mkdir()
    clock,rows = {},[]
    with timed(clock,"routing"):
        route = routing(root,mode)
    for k in cases.KEYS:
        with timed(clock,k):
            for view in cases.views(k):
                d = cases.design(root,k,view,mode)
                rows.extend(emit(dest,d,route[k],meta["base"]))
    if len(rows)!=40*24 or driver()!=initial or sources(folders)!=src:
        raise ValueError("Incomplete coverage or changed settings")
    table(dest/"decisions.tsv",rows)
    finish(dest,clock,src,initial,settings=meta)


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("mode",choices=cases.MODES)
    run(p.parse_args().mode)
