"""J020. Explain failure under a change of histories, not a second policy screen."""
import argparse
from collections import defaultdict

import numpy as np
import shift_extract as replay
from common import read,timed
from joint_evidence import base,code,finish,sources,verify
from joint_effects import member
from joint_scores import tab
from report import table
from witness_cases import pair_label
import ancestry_cases as cases
import candidate_changes as old


study = replay.study
registry = old.registry
MODES = study.MODES
KEYS = study.KEYS


def design(root,key,mode):
    if key not in KEYS or mode not in MODES:
        raise ValueError("Not a development U case")
    path = root/f"J020-{key}"
    meta = verify(path)
    if (meta["key"]!=key or meta["driver"]!=replay.driver() or
            meta["source"]!=sources(replay.paths(root,key))):
        raise ValueError("Unverified development evidence")
    folder = root/f"J016-{key}/stress-{mode}-R138"
    if meta["observed"][mode]!=replay.transfer.logic.inputs(folder,mode):
        raise ValueError("Inference changed")
    return folder,replay.transfer.remote.design(path,key,"stress",mode)


def observed(root,key,mode):
    folder,d = design(root,key,mode)
    item, = read(folder.parent/"inputs.json")
    case = study.trials.reference(item,study.trials.jr.case_inputs(item)[3])
    obs = study.assess.observed(folder,mode,case,set(case.owners),vars(d))
    if (not np.array_equal(obs.design.group,d.group) or
            not np.array_equal(member(d.code(),obs.calls),d.called)):
        raise ValueError("Inconsistent starting calls")
    obs.design = d
    obs.founder = pair_label(obs.names,case.origins,*d.tasks)
    obs.rates = study.trials.sh.design(key)
    return obs


def length_class(lengths,x,y):
    if (lengths<=0).any():
        raise ValueError("Bad protein length")
    a,b = lengths[x],lengths[y]
    low,high = np.minimum(a,b),np.maximum(a,b)
    return np.select([4*low<3*high,10*low<9*high],["lt75","75_90"],default="ge90")


def per_block(d,masks):
    # Would an entire rollback of damaged blocks also reintroduce mistakes?
    idx = d.scopes.wide[d.tasks.x]
    def hit(label):
        return np.bincount(idx[masks[label]],minlength=len(d.scopes.wide_ok))[idx]>0
    loss = hit("lost_tp")|hit("added_fp")
    gain = hit("removed_fp")|hit("added_tp")
    return np.select([loss&gain,loss,gain],["both","only_damage","only_benefit"],default="unchanged")


def score_bins(p):
    if p.ndim!=1 or not np.isfinite(p).all() or np.any((p<0)|(p>1)):
        raise ValueError("Not a probability")
    return np.searchsorted([.01,.1,.35,.5,.8,.95,.99],p,side="right")


def calibration(d,p,y,actual):
    bins = score_bins(p)
    if p.shape!=y.shape or y.shape!=actual.shape or actual.shape!=d.called.shape:
        raise ValueError("Misaligned labels")
    for prior in (True,False):
        for b in sorted(set(bins)):
            active = (d.called==prior)&(bins==b)
            if active.any():
                yield dict(mode=d.mode,prior=int(prior),bin=int(b),pairs=int(active.sum()),
                    speciation=int(actual[active].sum()),label=int(y[active].sum()),
                    mass=float(p[active].sum()),sse=float(np.square(p[active]-y[active]).sum()))


def aggregate(rows):
    values = defaultdict(lambda:dict.fromkeys(("pairs","speciation","label","mass","sse"),0))
    for r in rows:
        a = values[r["mode"],r["prior"],r["bin"]]
        for name in a:
            a[name]+=r[name]
    return [dict(mode=m,called=c,bin=k,pairs=r["pairs"],orthologs=r["speciation"],
            positive=r["label"],fraction=r["label"]/r["pairs"],mean_score=r["mass"]/r["pairs"],
            brier=r["sse"]/r["pairs"]) for (m,c,k),r in sorted(values.items())]


def one(obs,data,choice,expected,lengths):
    d = obs.design
    p,events = data["probability"],data["events"]
    result = study.assess.compare(obs,data)
    registry.exact(expected,result)
    records = list(old.one(obs,p,events,choice,expected))
    _,masks = old.classes(obs,p,events,choice)
    actual = member(d.code(),obs.truth)
    cal = list(calibration(d,p,cases.target(obs),actual))
    for label,groups in [("length_ratio",length_class(lengths,*d.tasks)),
            ("rollback",per_block(d,masks)),("score",score_bins(p))]:
        for name in np.unique(groups):
            records.append(dict(key=d.key,view=d.view,scale=obs.rates["rate"],mode=d.mode,
                    by=label,level=str(name),**old.counts(masks,groups==name)))
        records.extend(dict(r,by=label) for r in records.copy() if r["by"]=="view" and r["level"]=="outside")
    return records,cal


def driver():
    return {**replay.driver(),**code(__file__,old,study.assess,study.trials,cases,old.opt)}


def paths(root):
    return study.paths(root)+[root/"J017-stress"]+[root/f"J020-{key}" for key in KEYS]


def run(dest):
    root = base()
    files = paths(root)
    source,initial = sources(files),driver()
    dest.mkdir()
    clock,records,cal = {},[],[]
    journal = root/"J017-stress"
    verify(journal)
    previous = registry.unique(tab(journal/"histories.tsv"),("key","mode"))
    for key in KEYS:
        for mode in MODES:
            with timed(clock,key+"-"+mode):
                obs = observed(root,key,mode)
                path = root/f"J017-predict-{mode}-{key}"
                choice = verify(path)["choice"]
                with np.load(path/"stress.npz",allow_pickle=False) as f:
                    data = dict(f)
                seq = {}
                for f in (root/f"J016-{key}/panel/input").glob("*.fasta"):
                    with f.open() as fd:
                        seq.update({s.id:len(s) for s in study.trials.jr.SeqIO.parse(fd,"fasta")})
                if seq.keys()!=set(obs.names):
                    raise ValueError("Length coverage changed")
                hist,bins = one(obs,data,choice,previous.pop((key,mode)),
                                np.array([seq[k] for k in obs.names]))
                records.extend(hist)
                cal.extend(dict(key=key,**v) for v in bins)
    summary = old.aggregate(records)
    grouped = defaultdict(lambda:defaultdict(list))
    for r in summary:
        grouped[r["mode"],r["scale"]][r["by"]].append(r)
    for methods in grouped.values():
        if len({tuple(sum(row[k] for row in sub) for k in old.COUNTS) for sub in methods.values()})!=1:
            raise ValueError("Incompatible summary partitions")
    if previous or source!=sources(files) or initial!=driver():
        raise ValueError("Different source coverage")
    for name,results in (("changes",summary),("histories",records),("calibration",aggregate(cal)),
                         ("bins",cal)):
        table(dest/(name+".tsv"),results)
    finish(dest,clock,source,initial)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output")
    run(base()/parser.parse_args().output)
