"""J058. Fixed Seq decision on held histories, with deployment-only inputs."""
import numpy as np

from common import task_cpus, timed, read
from joint_evidence import base, code, finish, sources, verify
from joint_scores import tab
from report import table
import decision_transfer as transfer
import exterior_choice as choice
from exterior_choice import study, run, rule, reg, MODE
from exterior_project import ex, gate, cases


def driver():
    return {**choice.driver(), **transfer.driver(), **code(__file__)}


def paths(root):
    return [*run.paths(root),root/"J057-seq",root/choice.SELECTION]


def decision(root):
    folder = root/choice.SELECTION
    selection = read(folder/"choice.json")
    seal = verify(folder)
    review = verify(root/"J057-seq")
    if (set(selection)!=set(cases.MODES) or selection["phy"] is not None
            or seal["driver"]!=choice.driver() or seal["source"]!=sources(choice.paths(root))
            or selection!=seal["choice"] or read(ex.lock.HERE/"J057_choice.json")!=selection
            or review["driver"]!=run.driver() or review["source"]!=sources(run.paths(root))
            or review["chosen"]!=selection[MODE] or review["settings"]!=study.settings(root)
            or not selection[MODE] or selection[MODE]!=rule.policies().get(selection[MODE]["policy"])):
        raise ValueError("Unknown decision or incomplete evidence")
    return selection[MODE]


def intervention(d,blocks,z,settings):
    spec,primary = settings
    if d.mode!=MODE or spec!=rule.policies().get(spec.get("policy")):
        raise ValueError("Unsupported exterior test")
    plan = primary[0]
    p,q,scores = transfer.upstream.models(d,blocks,z,primary)
    raw = ex.project.method_scores(scores,plan["method"],len(d.called))
    alt = ex.project.project(d,blocks,scores,plan)[0]
    ev = gate.evidence.collect(d,blocks,alt,p,q,z)
    gain = gate.gains(d,blocks,alt,raw,plan,ev)
    info = rule.evidence_rows(d,blocks,alt,ev,p,q,z)
    accepted = rule.decision(info,spec)
    answer = gate.project(d,blocks,alt,ev,gain,accepted)
    return answer,raw,dict(initial=len(ev.blocks),edits=answer.replacements,ambiguous=answer.ambiguous,
                          greedy_splits=answer.large,joins=int(info[accepted,rule.JOIN].sum()),
                          splits=int(info[accepted,rule.SPLIT].sum()),mixed=int(info[accepted,rule.BOTH].sum()))


def evaluate(d,settings):
    return transfer.evaluate(d,settings,intervention)


def replay():
    if task_cpus()!=1:
        raise ValueError("One CPU required")
    root = base()
    src,initial = sources(paths(root)),driver()
    spec = decision(root)
    plan = ex.lock.decision(root,MODE)
    projection = study.verify_decisions(root)
    def records(folder,filename):
        return reg.unique((r for r in tab(folder/filename) if r["policy"]==spec["policy"]), ("key","view"))
    prior = records(root/"J057-seq","R138_histories.tsv")
    counts = records(projection,"decisions.tsv")
    first,second = ex.project.verify_scores(root,MODE)
    dest = root/"J058-seq"
    dest.mkdir()
    clock,rows = {},[]
    with timed(clock,"models"):
        if ex.lock.load(root,MODE)[0]!=plan:
            raise ValueError("Changed deployment tables")
    for k in cases.KEYS:
        with timed(clock,k):
            settings = spec,ex.selected.settings(first[k],second[k],plan)
            for obs in cases.observed(root,k,MODE):
                d = obs.design
                data,stats = evaluate(d,settings)
                fitted = ex.selected.fit.scores(root,first,second,d)
                p = ex.project.method_scores(fitted,plan["method"],len(d.called))
                with np.load(ex.filename(projection,k,d.view),allow_pickle=False) as f:
                    i, = np.flatnonzero(f["names"]==spec["policy"])
                    expected = f["groups"][i],f["events"][i]
                ex.selected.previous.same(d,data,expected,p)
                before = prior.pop((k,d.view))
                observed = ex.selected.previous.assess.compare(obs,data)
                reg.exact(before,{c:v for c,v in observed.items() if c in before})
                reg.exact(counts.pop((k,d.view)),dict(replaced=stats["edits"],
                          **{c:stats[c] for c in ("joins","splits","initial","mixed")}))
                rows.append(dict(key=k,view=d.view,mode=d.mode,policy=spec["policy"],links=len(p),
                                 added=len(data["added"]),removed=len(data["dropped"]),**stats))
    if prior or counts or len(rows)!=40 or src!=sources(paths(root)) or initial!=driver():
        raise ValueError("Replay incomplete")
    table(dest/"replay.tsv",rows)
    finish(dest,clock,src,initial,choice=spec,proposal=plan)


def load(root,mode):
    if mode!=MODE:
        raise ValueError("Seq only")
    selected = decision(root)
    primary = ex.lock.load(root,mode)
    pins = [root/name for name in ("J058-seq","J039-lock-seq","J024-lock-seq","J039-replay-seq")]
    seal = verify(pins[0])
    if (seal["choice"]!=selected or seal["source"]!=sources(paths(root))
            or seal["driver"]!=driver() or seal["proposal"]!=primary[0]):
        raise ValueError("Missing verified replay")
    return (selected,primary),pins


if __name__=="__main__":
    replay()
