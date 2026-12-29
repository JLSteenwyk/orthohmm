"""J048. From observed HMM and tree features to vetted whole-family revisions."""
import numpy as np

from common import timed
from joint_evidence import code
import relation_apply as previous
from relation_apply import rel,logic,assignment
import scope_gate as gate


def driver():
    return {**previous.driver(),**code(__file__,gate,gate.evidence)}


def models(d,blocks,z,settings):
    plan,models,schema = settings
    stage = previous.method(plan)
    mode = d.mode
    if (plan["mode"]!=mode or plan["move"] or set(models)!={"profile",stage}
            or tuple(schema)!=rel.FIELDS[mode][:rel.SETS[mode][stage]]):
        raise ValueError("Unexpected proposal")
    profile = np.column_stack((z,rel.profile.contrasts(mode,d.sp,blocks,z)))
    p = logic.numeric.score(models["profile"],profile,len(rel.profile.FIELDS[mode]))
    raw = rel.evidence(mode,int(d.sp.max())+1,d.sp,blocks,d.called,d.guide,profile,p)
    q = logic.numeric.score(models[stage],raw,len(schema))
    return p,q,{"profile":p,stage:q}


def intervention(d,blocks,z,settings):
    choice,primary,model = settings
    if (choice.get("mode")!=d.mode or choice!=gate.policies(d.mode).get(choice.get("policy"))
            or (model is None)!=(choice["model"] is None)):
        raise ValueError("Unexpected gate")
    plan = primary[0]
    p,q,scores = models(d,blocks,z,primary)
    raw = previous.project.method_scores(scores,plan["method"],len(d.called))
    proposal = previous.project.project(d,blocks,scores,plan)[0]
    ev = gate.evidence.collect(d,blocks,proposal,p,q,z)
    weights = gate.gains(d,blocks,proposal,raw,plan,ev)
    confidence = {} if model is None else {
        choice["model"]:logic.numeric.score(model,ev.features,len(gate.evidence.FIELDS[d.mode]))}
    keep = gate.decide(ev,confidence,choice)
    final = gate.project(d,blocks,proposal,ev,weights,keep)
    return final,raw,dict(initial=len(ev.blocks),edits=final.replacements,ambiguous=final.ambiguous,
                          greedy_splits=final.large)


def evaluate(d,settings):
    blocks = assignment.prepare(d,"linked")
    result,p,info = intervention(d,blocks,d.z,settings)
    active = result.called(d.called)
    keys = d.code()
    guide = dict(left=d.guide[0],right=d.guide[1]) if d.mode=="phy" else {}
    return dict(group=result.group,events=result.events,prior_group=d.group,sp=d.sp,
                added=np.sort(keys[active&~d.called]),dropped=np.sort(keys[d.called&~active]),
                x=d.tasks.x,y=d.tasks.y,called=d.called,probability=p,**guide),info


def forecast(folder,dest,key,view,settings,threads,clock):
    mode = settings[0]["mode"]
    initial = logic.inputs(folder,mode)
    with timed(clock,view+":features"):
        d,stats = logic.design(folder,key,view,previous.original.blueprint(mode),threads)
    with timed(clock,view+":predict"):
        data,out = evaluate(d,settings)
    with timed(clock,view+":seal"):
        np.savez_compressed(dest/f"{view}.npz",**data)
    if initial!=logic.inputs(folder,mode):
        raise ValueError("Production controls changed")
    return dict(key=key,view=view,mode=mode,**stats,**out),initial
