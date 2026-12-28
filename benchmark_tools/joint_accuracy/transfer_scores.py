"""Independent reconstruction of whole predictions from frozen edit lists."""
from types import SimpleNamespace
import numpy as np

from common import WORKING,read
import ancestry_check as check
from ancestry_scopes import components,members
import joint_effects as effects
import joint_groups as roots
import joint_scores as scores
from witness_cases import Scored,encode_pairs,pair_code


def history_check(mode,data,src):
    """Recover changed blocks from event coverage, without the solver's geometry."""
    x,y,ev = (data[k] for k in ("x","y","events"))
    if np.any(ev<-2) or ev.shape!=x.shape or x.shape!=y.shape:
        raise ValueError("Broken witness")
    changed = ev!=-2
    n = len(src)
    group,sp = data["group"],data["sp"]
    joined = components(x[changed],y[changed],n)
    touched = np.bincount(joined)[joined]>1
    if not np.array_equal(src[~touched],group[~touched]) or (group[touched]<n).any():
        raise ValueError("Escaped replacement")
    if (np.any((joined[x]==joined[y])!=changed) or
            len(np.unique(pair_code(x,y,n)))!=len(x) or (x>=y).any() or (sp[x]==sp[y]).any()):
        raise ValueError("Inconsistent replacement coverage")
    if mode=="phy":
        guide = data["left"],data["right"]
    pos = np.full(n,-1,np.int32)
    for k,m in enumerate(members(joined)):
        if len(m)<2:
            continue
        here = joined[x]==k
        count = np.bincount(sp[m])
        if (int(here.sum())*2!=len(m)**2-count@count or not np.isin(group[m],n+m).all()
                or not np.any((ev[here]>=0)!=data["called"][here])):
            raise ValueError("Invalid replacement block")
        if mode=="phy":
            pos[m] = np.arange(len(m))
            check.witness(sp[m],guide,pos[x[here]],pos[y[here]],ev[here],group[m])
        elif not np.array_equal(ev[here]>=0,group[x[here]]==group[y[here]]):
            raise ValueError("Bad sequence projection")


def rebuild(obs,data):
    d = obs.design
    src = d.group
    n = len(src)
    group = data["group"]
    if (not np.array_equal(data["prior_group"],src) or not np.array_equal(data["sp"],d.sp)
            or src.shape!=group.shape or group.min()<0 or group.max()>=2*n):
        raise ValueError("Different original partition")
    added = data["added"]
    if "events" not in data:
        i,j = divmod(obs.calls,n)
        dropped = obs.calls[group[i]!=group[j]]
        effects.verify_projection(obs,group,added,dropped)
    else:
        dropped = data["dropped"]
        indices = pair_code(data["x"],data["y"],n)
        prior = effects.member(indices,obs.calls)
        after = np.where(data["events"]==-2,prior,data["events"]>=0)
        if (not np.array_equal(prior,data["called"])
                or not np.array_equal(added,np.sort(indices[after&~prior]))
                or not np.array_equal(dropped,np.sort(indices[~after&prior]))):
            raise ValueError("Changed calls differ from event records")
        history_check(d.mode,data,src)
    return group,added,dropped


def independent(obs,group,added,dropped):
    new = set(added)|(set(obs.calls)-set(dropped))
    n = len(obs.names)
    if len(new)!=len(obs.calls)+len(added)-len(dropped):
        raise ValueError("Unexpected pair count")
    calls = {tuple(sorted([obs.names[k//n],obs.names[k%n]])) for k in new}
    assignments = dict(zip(obs.names,group))
    case = obs.case
    if len(calls)!=len(new) or any(assignments[x]!=assignments[y] or case.owners[x]==case.owners[y]
                                    for x,y in calls):
        raise ValueError("Illegal prediction")
    if obs.design.mode=="seq" and calls!=scores.grouped(assignments,case.owners):
        raise ValueError("Pair output differs from the partition")
    return calls


def compare(obs,data):
    counter = effects.Counter(obs)
    group,added,dropped = rebuild(obs,data)
    result = counter.compare(added,dropped)
    calls = independent(obs,group,added,dropped)
    case = obs.case
    manual = scores.measures(calls,case.truth,case.owners)
    if any(manual[k]!=result[k] for k in counter.base):
        raise ValueError("Different independent counts")
    breakdown = case.strata(calls)
    for label in ("founder","other"):
        if any(result[label+"_"+k]!=breakdown[label+"_"+k] for k in ("tp","fp","fn")):
            raise ValueError("Different duplication classes")
    for k in ("fp_recent","fp_ancestral","fp_unrelated"):
        result[k] = breakdown[k]
    founder = roots.founders(obs)
    before = roots.compare(founder,obs.design.group)
    after = roots.compare(founder,group)
    result.update(**after,**{"d_"+k:v-before[k] for k,v in after.items()})
    result.update({"prior_"+k:v for k,v in counter.base.items()})
    result["coverage"] = manual["coverage"]
    result["d_coverage"] = manual["coverage"]-obs.status["coverage"]
    return result


def observed(folder,mode,case,common,data):
    path = folder/"out"/WORKING/"high_sensitivity_checkpoint/gene_names.txt"
    names = path.read_text().splitlines()
    group,calls = scores.production_evidence(folder,mode,"R138",case.owners)
    if (len(names)!=len(case.owners) or set(names)!=case.owners.keys() or
            len(data["sp"])!=len(names) or not common<=case.owners.keys()):
        raise ValueError("Changed gene identifiers")
    owner = {case.owners[g]:s for g,s in zip(names,data["sp"])}
    if (len(set(owner.values()))!=len(owner) or
           any(owner[case.owners[g]]!=s for g,s in zip(names,data["sp"]))):
        raise ValueError("Changed species labels")
    design = SimpleNamespace(group=np.array([group[g] for g in names]),sp=data["sp"],mode=mode,
                             atom=data.get("atom"))
    return Scored(design,None,names,encode_pairs(case.truth,names),encode_pairs(calls,names),
                  np.array([case.kinds[g] in ("ancient","mixed") for g in names]),
                  np.array([g in common for g in names]),{},read(folder/"status.json"),case)


def evaluate(path,folder,mode,case,common):
    with np.load(path,allow_pickle=False) as arrays:
        data = dict(arrays)
    obs = observed(folder,mode,case,common,data)
    return compare(obs,data)
