"""J056. Held Seq assignments and diagnostic matched ablations on D/U."""
import numpy as np

from common import task_cpus, timed
from joint_evidence import base, code, finish, sources, verify
from report import table
import split_study as diagnostic
from split_study import study, ex, gate, cases
import exterior_rule as rule


MODE = "seq"


def driver():
    return {**diagnostic.driver(), **code(__file__,rule)}


def paths(root):
    return [*diagnostic.paths(root,MODE), root/"J055-seq"]


def settings(root):
    meta = study.spec(root,MODE)
    if meta["reference"]["policy"]!="agree_50" or meta["base"]["method"]!="mean_combined":
        raise ValueError("Incorrect Seq references")
    return dict(plan=meta["base"],prior=meta["reference"],rules=rule.policies(True))


def verify_decisions(root):
    folder = root/"J056"
    proof = verify(folder)
    if (proof["source"]!=sources(paths(root)) or proof["driver"]!=driver()
            or proof["settings"]!=settings(root)):
        raise ValueError("Decision changed")
    return folder


def emit(root,dest,d,folders,meta):
    plan = meta["plan"]
    blocks, scores, alt, ev = ex.ballot(d,folders,plan)
    ex.original(root,d,plan,alt)
    p = ex.project.method_scores(scores, plan["method"], len(d.called))
    values = gate.gains(d,blocks,alt,p,plan,ev)
    predicates = rule.evidence_rows(d,blocks,alt,ev,scores["profile"],scores["combined"],d.z)
    rows, groups, events, decisions = [],[],[],[]
    refs = {k:plan[k] for k in ("method","scope","t","b")}
    for name,pol in meta["rules"].items():
        keep = rule.decision(predicates,pol,diagnostics=True)
        result = gate.project(d,blocks,alt,ev,values,keep)
        rows.append(dict(key=d.key,view=d.view,mode=d.mode,policy=name,**refs,initial=len(ev.blocks),
                    replaced=result.replacements,changed=int(ev.counts[keep].sum()),gain=result.gain,
                    joins=int(predicates[keep,rule.JOIN].sum()),splits=int(predicates[keep,rule.SPLIT].sum()),
                    mixed=int(predicates[keep,rule.BOTH].sum())))
        groups.append(result.group)
        events.append(result.events)
        decisions.append(keep)
    np.savez_compressed(ex.filename(dest,d.key,d.view),names=np.array(list(meta["rules"])),
                        accept=np.stack(decisions),blocks=ev.blocks,predicates=predicates,
                        groups=np.stack(groups),events=np.stack(events))
    return rows


def run():
    if task_cpus()!=1:
        raise ValueError("One CPU per experiment")
    root = base()
    files = paths(root)
    src,initial = sources(files),driver()
    meta = settings(root)
    prior = verify(files[-1])
    if (prior["driver"]!=diagnostic.driver() or prior["mode"]!=MODE or prior["source"]!=sources(files[:-1])):
        raise ValueError("Changed split diagnostics")
    dest = root/"J056"
    dest.mkdir()
    clock, rows = {}, []
    with timed(clock,"inputs"):
        study.audit(root,MODE)
        route = study.study.routing(root,MODE)
    for k in cases.KEYS:
        with timed(clock,k):
            for v in cases.views(k):
                rows.extend(emit(root,dest,cases.design(root,k,v,MODE),route[k][0],meta))
    if len(rows)!=48*40 or driver()!=initial or sources(files)!=src:
        raise ValueError("Decisions missing or changed")
    table(dest/"decisions.tsv",rows)
    finish(dest,clock,src,initial,settings=meta)


if __name__=="__main__":
    run()
