"""J039-J040. Evaluate only a locked two-stage model; recover whole memberships or events."""
import numpy as np

import relationship_project as project
from relationship_project import rel,assignment
import mixed_apply as original
from joint_evidence import code
from common import timed


logic = original.logic


def driver():
    return {**project.driver(),**original.driver(),**code(__file__)}


def method(choice):
    if (choice is None or choice.get("mode") not in rel.SETS or
            choice!=project.policies(choice["mode"]).get(choice.get("policy"))):
        raise ValueError("Not a J038 trial")
    return choice["method"].removeprefix("mean_")


def intervention(d,blocks,z,settings):
    plan,models,fields = settings
    mode = d.mode
    key = method(plan)
    if (plan["mode"]!=mode or key=="profile" or set(models)!={"profile",key}
            or tuple(fields)!=rel.FIELDS[mode][:rel.SETS[mode][key]]):
        raise ValueError("Unexpected relation settings")
    initial = np.column_stack((z,rel.profile.contrasts(mode,d.sp,blocks,z)))
    p = logic.numeric.score(models["profile"],initial,len(rel.profile.FIELDS[mode]))
    z = rel.evidence(mode,int(d.sp.max())+1,d.sp,blocks,d.called,d.guide,initial,p)
    scores = {"profile":p,key:logic.numeric.score(models[key],z,len(fields))}
    result,_,_ = project.project(d,blocks,scores,plan)
    if logic.check.verify(d,blocks,result.group,result.events)!=result.replacements:
        raise ValueError("Invalid event products")
    return result,project.method_scores(scores,plan["method"],len(p))


def evaluate(d,settings):
    blocks = assignment.prepare(d,"linked")
    result,p = intervention(d,blocks,d.z,settings)
    called = result.called(d.called)
    ids = d.code()
    guide = dict(left=d.guide[0],right=d.guide[1]) if d.mode=="phy" else {}
    summary = dict(edits=result.replacements,ambiguous=result.ambiguous,greedy_splits=result.large)
    return dict(group=result.group,events=result.events,prior_group=d.group,
                added=np.sort(ids[called&~d.called]),dropped=np.sort(ids[d.called&~called]),
                sp=d.sp,x=d.tasks.x,y=d.tasks.y,called=d.called,probability=p,**guide),summary


def forecast(folder,dest,key,view,settings,threads,clock):
    mode = settings[0]["mode"]
    initial = logic.inputs(folder,mode)
    with timed(clock,view+":features"):
        d,stats = logic.design(folder,key,view,original.blueprint(mode),threads)
    with timed(clock,view+":predict"):
        data,out = evaluate(d,settings)
    with timed(clock,view+":seal"):
        np.savez_compressed(dest/f"{view}.npz",**data)
    if initial!=logic.inputs(folder,mode):
        raise ValueError("Changed forecast input")
    return dict(key=key,view=view,mode=mode,**stats,**out),initial
