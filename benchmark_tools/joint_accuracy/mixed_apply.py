"""J025. Transfer one locked policy from observed production output only."""
import numpy as np

import transfer_logic as logic
from joint_evidence import code
from common import timed
import profile_contrast as contrast
import risk_projection as risk


def driver():
    return {**logic.driver(),**code(__file__,contrast,risk)}


def blueprint(mode):
    return dict(mode=mode,stage="J015",method="augmented")


def intervention(d,blocks,z,settings):
    record,models,fields = settings
    mode = d.mode
    needed = risk.METHODS[:2] if record["method"]=="agreement" else (record["method"],)
    if "profile" in models:
        extra = contrast.contrasts(mode,d.sp,blocks,z)
        z = np.column_stack((z,extra))
    if (set(models)!=set(needed) or tuple(fields)!=contrast.FIELDS[mode][:z.shape[1]]
            or len(fields)!=z.shape[1] or not record["eligible"]):
        raise ValueError("Unmatched model or input fields")
    scores = {k:logic.numeric.score(v,z,len(contrast.FIELDS[mode] if k=="profile" else
                contrast.dense.FIELDS[mode])) for k,v in models.items()}
    proposal = risk.propose(d,blocks,scores,record)
    count = logic.check.verify(d,blocks,proposal.group,proposal.events)
    if count!=proposal.replacements:
        raise ValueError("Invalid event record")
    return proposal,risk.evidence(scores,d.called,record["method"])


def evaluate(d,settings):
    blocks = risk.rules.prepare(d,"linked")
    proposal,p = intervention(d,blocks,d.z,settings)
    calls = proposal.called(d.called)
    codes = d.code()
    fields = dict(left=d.guide[0],right=d.guide[1]) if d.mode=="phy" else {}
    summary = dict(edits=proposal.replacements,ambiguous=proposal.ambiguous,greedy_splits=proposal.large)
    return dict(group=proposal.group,events=proposal.events,prior_group=d.group,
                added=np.sort(codes[calls&~d.called]),dropped=np.sort(codes[d.called&~calls]),
                sp=d.sp,x=d.tasks.x,y=d.tasks.y,called=d.called,probability=p,**fields),summary


def forecast(folder,dest,key,view,settings,threads,clock):
    mode = settings[0]["mode"]
    initial = logic.inputs(folder,mode)
    with timed(clock,view+":features"):
        d,stats = logic.design(folder,key,view,blueprint(mode),threads)
    with timed(clock,view+":predict"):
        data,out = evaluate(d,settings)
    with timed(clock,view+":seal"):
        np.savez_compressed(dest/f"{view}.npz",**data)
    if initial!=logic.inputs(folder,mode):
        raise ValueError("Source changed during prediction")
    return dict(key=key,view=view,mode=mode,**stats,**out),initial
