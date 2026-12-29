"""J060. Check exact, batched HMM inference and output products on held D/U cases."""
import argparse

import numpy as np

from common import timed,task_cpus
from joint_evidence import base,code,finish,sources,verify
from joint_scores import tab
from report import table
import decision_stream as stream
import scope_panels
import lineage_panels
import exterior_panels
import scope_replay as scope
from scope_replay import ex,cases,reg
import paired_series as series


PLANS = {p.STUDY:p for p in (scope_panels,lineage_panels,exterior_panels)}
APPS = {"J048":scope.app,"J054":lineage_panels.replay,"J059":exterior_panels.replay}
LIMITS = (1319,3701,7717,120119)


def driver(plan):
    return {**stream.driver(),**series.driver(plan),**code(__file__)}


def folder(root,plan,mode):
    return root/f"J060-{plan.STUDY}-{mode}"


def settings(root,plan,mode):
    stage = list(plan.KEYS)[1]
    approved,loaded,receipts,permit = series.authorize(plan,stage)
    if mode not in approved:
        raise ValueError("No stress approval")
    fixed = loaded[mode][0]
    prefix = {"J048":"J046-"+mode,"J054":"J051-"+mode,"J059":"J056"}[plan.STUDY]
    prior = {"J048":"J047-replay-"+mode,"J054":"J053-"+mode,"J059":"J058-"+mode}[plan.STUDY]
    inputs = [root/prefix,root/prior,root/"J029-seal",root/f"J031-{mode}"]
    check = verify(inputs[3])
    if (check["driver"]!=stream.earlier.driver() or check["source"]!=sources(stream.earlier.paths(root,mode))
            or verify(inputs[1])["choice"]!=fixed or not verify(inputs[0])["files"]):
        raise ValueError("Technical reference changed")
    src = sources(inputs)
    if any(receipts[k]!=src[k] for k in src if k in receipts):
        raise ValueError("Contradictory sources")
    return dict(mode=mode,study=plan.STUDY,policy=fixed,permit=permit,projection=prefix,replay=prior),src|receipts


def held(root,meta):
    mode = meta["mode"]
    plan = ex.lock.decision(root,mode)
    first,second = ex.project.verify_scores(root,mode)
    routes = scope.study.routing(root,mode) if meta["study"]=="J048" else None
    for i,k in enumerate(cases.KEYS):
        values = (meta["policy"],ex.selected.settings(first[k],second[k],plan))
        if routes is not None:
            values += (scope.table_model(routes[k][2],meta["policy"]),)
        yield k,values,LIMITS[i%len(LIMITS)],(first,second)


def audit(root,plan,mode):
    dest = folder(root,plan,mode)
    proof = verify(dest)
    meta,src = settings(root,plan,mode)
    observed = list(tab(dest/"products.tsv"))
    if (proof["driver"]!=driver(plan) or proof["meta"]!=meta or proof["source"]!=src or len(observed)!=40
            or [(r["key"],r["view"]) for r in observed]!=list(scope.review.audit.WINDOWS)):
        raise ValueError("Technical record changed")
    return dest


def check(root, k, view, meta, settings_, limit, application, records, held_scores):
    mode = meta["mode"]
    d = cases.design(root,k,view,mode)
    data,stats = application.evaluate(d,settings_)
    with np.load(ex.filename(root/meta["projection"],k,view),allow_pickle=False) as f:
        i, = np.flatnonzero(f["names"]==meta["policy"]["policy"])
        expected = f["groups"][i],f["events"][i]
    fitted = ex.selected.fit.scores(root,*held_scores,d)
    p = ex.project.method_scores(fitted,settings_[1][0]["method"],len(d.called))
    ex.selected.previous.same(d,data,expected,p)
    prior = records.pop((k,view))
    reg.exact(prior,dict(policy=meta["policy"]["policy"],links=len(d.called),added=len(data["added"]),
                         removed=len(data["dropped"]),**stats))
    src = stream.audit.folder_for(root,mode,k,view)
    out = stream.compare(src,d,data,stats,settings_,application.intervention,limit)
    return dict(study=meta["study"],key=k,view=view,mode=mode,policy=meta["policy"]["policy"],**out)


def run(plan,mode):
    if task_cpus()!=1:
        raise ValueError("Require one CPU")
    root = base()
    stream.audit.jr.identities()
    cpus = stream.audit.jr.cli.sim.pin_cores(1)
    initial = driver(plan)
    meta,src = settings(root,plan,mode)
    prior = reg.unique(tab(root/meta["replay"]/"replay.tsv"),("key","view"))
    dest = folder(root,plan,mode)
    dest.mkdir()
    clock,entries = {},[]
    for k,params,limit,scores in held(root,meta):
        with timed(clock,k):
            for v in cases.views(k):
                entries.append(check(root,k,v,meta,params,limit,APPS[plan.STUDY],prior,scores))
    if len(entries)!=40 or prior or settings(root,plan,mode)!=(meta,src) or driver(plan)!=initial:
        raise ValueError("Changed evidence or partial replay")
    table(dest/"products.tsv",entries)
    finish(dest,clock,src,initial,meta=meta,cpus=cpus)


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("study",choices=PLANS)
    p.add_argument("mode",choices=cases.MODES)
    args = p.parse_args()
    run(PLANS[args.study],args.mode)
