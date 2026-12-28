"""J013. Validate expanded observations and attach labels only in the evaluation path."""
import numpy as np

from joint_evidence import sources,verify
from joint_effects import member
from witness_cases import pair_label
import ancestry_cases as origin
from witness_extract import VIEWS
from remote_dense import FIELDS
import remote_rescore as rescore


def paths(root,keys):
    return origin.paths(root,keys)+[root/f"{stage}-{key}" for key in keys for stage in ("J012b","J013b")]


def check(root,key,mode):
    inputs = paths(root,[key])
    receipt = verify(inputs[-1])
    if (receipt["key"]!=key or receipt["source"]!=sources(inputs[:-1]) or
            receipt["driver"]!=rescore.driver() or tuple(receipt["columns"][mode])!=FIELDS[mode]):
        raise ValueError("Different local evidence product")
    return inputs[-1]


def design(folder,key,view,mode):
    with np.load(folder/f"{view}-{mode}.npz",allow_pickle=False) as a:
        guide = (a["left"],a["right"]) if mode=="phy" else ()
        s = origin.Scopes(a["local"],a["wide"],a["local_ok"],a["wide_ok"],
                          int(a["links"]),int(a["overflow"]))
        z = a["z"]
        if not np.isfinite(z).all() or z.shape!=(len(a["x"]),len(FIELDS[mode])):
            raise ValueError("Bad local evidence")
        d = origin.Observed(key,view,mode,a["sp"],a["group"],a["source"],s,
                origin.Interactions(a["x"],a["y"]),a["called"],z[:,:len(origin.FIELDS[mode])],guide)
    d.validate()
    d.z = z
    return d


def cases(root,key,mode):
    folder = check(root,key,mode)
    for obs in origin.cases(root,key,mode):
        previous = obs.design
        d = design(folder,key,previous.view,mode)
        if (not np.array_equal(d.group,previous.group) or
                not np.array_equal(d.scopes.local,previous.scopes.wide) or
                not np.array_equal(d.source,previous.source) or not np.array_equal(d.sp,previous.sp) or
                any(not np.array_equal(a,b) for a,b in zip(d.guide,previous.guide,strict=True))):
            raise ValueError("Changed upstream inputs")
        if not np.array_equal(d.called,member(d.code(),obs.calls)):
            raise ValueError("Prior status mismatch")
        if not np.array_equal(np.sort(d.code()[d.domain("base")]),np.sort(previous.code())):
            raise ValueError("Dropped prior evidence")
        obs.design = d
        obs.founder = pair_label(obs.names,obs.case.origins,*d.tasks)
        yield obs
