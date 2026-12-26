"""R336. Score-only external competition in the proposed partner taxon."""
from collections import defaultdict
import os
import sys

import numpy as np

import slot_rivals as rivals
from common import REC,digest,timed,write
from family_space import edge_keys
from panel import rows
from partial_review import source
from reference import contains
from report import table

study = rivals.job.study
path = study.path
CUTS = ("observed","close","stronger")
LEVELS = ("whole","local")


def competitors(g,sp,pairs,z):
    """Return oriented external maxima for unique group partners."""
    n = len(g)
    x,y = np.divmod(pairs,n)
    left,right = np.r_[x,y],np.r_[y,x]
    pos = path.lookup(z,left*n+right)
    codes = left*n+sp[right]
    slots,first,ix = np.unique(codes,return_index=True,return_inverse=True)
    recipient = g[right[first]]
    if not np.array_equal(recipient[ix],g[right]):
        raise ValueError("Multiple target groups per slot")
    take = np.flatnonzero(z["evalue"]<1e-4)
    q,t = np.divmod(z["keys"][take],n)
    loc = q*n+sp[t]
    sel = contains(slots,loc)
    index = np.searchsorted(slots,loc[sel])
    outside = g[t[sel]]!=recipient[index]
    best = np.full(len(slots),-np.inf)
    np.maximum.at(best,index[outside],z["score"][take[sel][outside]])
    return best[ix].reshape(2,-1),z["score"][pos].reshape(2,-1)


def veto(g,pairs,best,oriented):
    """Veto the full join, or individual edges if every member remains linked."""
    n = len(g)
    x,y = np.divmod(pairs,n)
    _,idx = np.unique(edge_keys(g,x,y),return_inverse=True)
    members,ix = np.unique(np.r_[x,y],return_inverse=True)
    left,right = np.split(ix,2)
    for name,rival in zip(CUTS,(np.isfinite(best),best>=.85*oriented,best>oriented),strict=True):
        bad = rival.any(axis=0)
        whole = np.bincount(idx[bad],minlength=int(idx.max(initial=-1))+1)==0
        covered = np.zeros(len(members),bool)
        covered[left[~bad]] = True
        covered[right[~bad]] = True
        missing = ~(covered[left]&covered[right])
        local = np.bincount(idx[missing],minlength=len(whole))==0
        if np.any(whole&~local):
            raise ValueError("Join inconsistency")
        yield name+":whole",whole,pairs[whole[idx]]
        yield name+":local",local,pairs[local[idx]&~bad]


def policies(base,g,sp,prior,h,info,pairs,z):
    order = np.sort(pairs)
    best,actual = competitors(g,sp,order,z)
    for label,use,keys in path.policies(base,g,sp,prior,h,info,order,z):
        if not rivals.diagnosis.chosen(label):
            continue
        yield label,use,keys
        ix = np.searchsorted(order,keys)
        for suffix,mask,extra in veto(g,keys,best[:,ix],actual[:,ix]):
            allowed = np.flatnonzero(use)
            if len(allowed)!=len(mask):
                raise ValueError("Incomplete supported groups")
            accepted = use.copy()
            accepted[allowed] = mask
            yield label+":"+suffix,accepted,extra


def hypotheses(g,sp,prior,h,items,z):
    for base,info,pairs in items:
        yield from policies(base,g,sp,prior,h,info,pairs,z)


def cases(stage,folder,row,expected,nominate=None):
    key = f"{stage}_{row['condition']}_{row['seed']}"
    _,arms,sp,lengths,h,truth = study.trial.simulated(row,stage,folder)
    p = rivals.SOURCE/(key+".npz")
    if ("phy" in arms)!=p.exists():
        raise ValueError("Missing data")
    if "phy" not in arms:
        return
    z = dict(np.load(p))
    g,prior = z["g"],z["native"]
    if not np.array_equal(arms["phy"][0],z["primary"]) or not np.array_equal(sp,z["sp"]):
        raise ValueError("R335 controls")
    reference = study.trial.summary(prior,truth)
    items = []
    for base in study.BASES:
        pairs = z[base]
        groups,count = np.unique(edge_keys(g,*np.divmod(pairs,len(g))),return_counts=True)
        a,b = np.divmod(groups,len(g))
        items.append((base,dict(a=a,b=b,n=count),pairs))
    if nominate is None:
        variants = [("",z)]
    else:
        root = folder/f"{row['condition']}_{row['seed']}"/"seq"
        variants = nominate(key,root,lengths,g,sp,items,z)
    for prefix,evidence in variants:
        for label,use,extra in hypotheses(g,sp,prior,h,items,evidence):
            original = rivals.diagnosis.chosen(label)
            if np.any(contains(prior,extra)):
                raise ValueError("Duplicate edge")
            now = study.trial.summary(np.sort(np.r_[prior,extra]),truth)
            change = {"d_"+k:v-reference[k] for k,v in now.items()}
            if original:
                identity = stage,row["condition"],int(row["seed"]),label,prefix
                if expected.pop(identity)!=(change["d_tp"],change["d_fp"]):
                    raise ValueError("Counterfactual control")
                continue
            yield dict(stage=stage,condition=row["condition"],seed=row["seed"],experiment=prefix+label,
                    joins=int(use.sum()),additions=len(extra),**now,**change)


def screen(data,variants):
    members = defaultdict(list)
    for r in data:
        members[r["experiment"],r["stage"],r["condition"]].append(r)
    labels = sorted({a for a,s,c in members})
    if len(labels)!=54*variants or len(members)!=len(labels)*14:
        raise ValueError("Missing methods or conditions")
    strata,combined = [],[]
    for name in labels:
        recent = []
        for phase,n in study.COUNTS.items():
            group = []
            for (e,stage,condition),part in sorted(members.items()):
                if (e,stage)!=(name,phase):
                    continue
                if len(part)!=len({r["seed"] for r in part}):
                    raise ValueError("Duplicate seed")
                recent.append(dict(experiment=e,stage=stage,condition=condition,**study.branch(part)))
                group.extend(part)
            if len(group)!=n:
                raise ValueError("Changed denominator")
            combined.append(dict(experiment=name,stage=phase,**study.branch(group)))
        if len(recent)!=14:
            raise ValueError("Condition count")
        minima = {k:min(r["d_"+k] for r in recent) for k in ("precision","recall","f1")}
        advance = min(minima.values())>=0 and min(r["tp_added"] for r in combined[-2:])>0
        for v in combined[-2:]:
            v.update(min_dp=minima["precision"],min_dr=minima["recall"],min_df=minima["f1"],advance=advance)
        strata.extend(recent)
    return strata,combined


def run(dest,names=("",),nominate=None):
    study.probe.validate()
    dest.mkdir()
    stamp = source(rivals.SOURCE)
    source(rivals.STUDY)
    if stamp["code"]!=digest(rivals.job.__file__) or stamp["method"]!=digest(study.probe.__file__):
        raise ValueError("Changed parent")
    expected = {(r["stage"],r["condition"],int(r["seed"]),r["experiment"],prefix):
            tuple(int(r[k]) for k in ("d_tp","d_fp")) for r in rows(rivals.STUDY/"cases.tsv")
            if rivals.diagnosis.chosen(r["experiment"]) for prefix in names}
    if len(expected)!=882*len(names):
        raise ValueError("Bad controls")
    data,clock = [],{}
    for stage,folder,row in study.trial.sim_cases():
        with timed(clock,f"{stage}_{row['condition']}_{row['seed']}"):
            data.extend(cases(stage,folder,row,expected,nominate))
    if expected or len(data)!=54*98*len(names):
        raise ValueError("Incomplete scores")
    strata,summary = screen(data,len(names))
    for name,values in (("cases",data),("strata",strata),("summary",summary)):
        table(dest/(name+".tsv"),values)
    if nominate is not None:
        nominate.save(dest)
    write(dest/"verified.json",dict(dataset="exposed",job=os.environ["SLURM_JOB_ID"],clock=clock,
       parent=digest(rivals.SOURCE/"verified.json"),code=digest(__file__),
       files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1])
