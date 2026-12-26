"""R335b. Detectability of competing copies with exhaustive HMM evidence."""
from collections import Counter
import os
import sys

import numpy as np
import slot_exhaustive as job
import path_diagnosis as diagnosis
from common import REC,digest,timed,write
from family_space import edge_keys
from panel import rows
from partial_review import source
from reference import contains,packed
from report import table

SOURCE = REC/"results/R335-exposed"
STUDY = REC/"results/R332-dev"
path = job.study.path


def spectrum(z,proposals,truth):
    sp,g = z["sp"],z["g"]
    n = len(sp)
    q,v = np.divmod(z["keys"],n)
    nt = int(sp.max())+1
    by_slot = q*nt+sp[v]
    order = np.argsort(by_slot,kind="stable")
    sorted_slots = by_slot[order]
    correct = contains(truth,packed(q,v,n))
    x,y = np.divmod(proposals,n)
    capacity = np.bincount(sp)
    for a,b in ((x,y),(y,x)):
        code = a*nt+sp[b]
        pos = path.lookup(z,a*n+b)
        lo = np.searchsorted(sorted_slots,code)
        count = np.searchsorted(sorted_slots,code,side="right")-lo
        if not np.array_equal(count,capacity[sp[b]]):
            raise ValueError("Unaudited part of a target proteome")
        index = np.repeat(np.arange(len(code)),count)
        starts = np.repeat(np.cumsum(count)-count,count)
        idx = order[lo[index]+np.arange(len(index))-starts]
        if not np.all(q[idx]==a[index]) or not np.all(sp[v[idx]]==sp[b[index]]):
            raise ValueError("Wrong oriented slot")
        data = {}
        primary = v[idx]==b[index]
        sig = z["evalue"][idx]<1e-4
        score = z["score"][idx]
        observed = z["score"][pos[index]]
        if int(primary.sum())!=len(a):
            raise ValueError("Missing requested proposal")
        for domain,same in (("all",~primary),("external",g[v[idx]]!=g[b[index]])):
            for tag,filter_ in (("observed",sig),("close",sig&(score>=.85*observed)),
                                ("stronger",sig&(score>observed))):
                for name,where in (("any",same),("true",same&correct[idx])):
                    key = domain,tag,name
                    data[key] = np.bincount(index[where&filter_],minlength=len(a))>0
            data[domain,"present","true"] = np.bincount(index[same&correct[idx]],minlength=len(a))>0
        yield data


def evaluate(z,h,truth,expected,condition):
    proposals = np.unique(np.concatenate([z[name] for name in job.study.BASES]))
    directions = list(spectrum(z,proposals,truth))
    first,second = directions
    n = len(z["g"])
    g = z["g"]
    for base in job.study.BASES:
        pairs = z[base]
        u,v = np.divmod(pairs,n)
        groups,count = np.unique(edge_keys(g,u,v),return_counts=True)
        a,b = np.divmod(groups,n)
        info = dict(a=a,b=b,n=count)
        for name,_,keys in path.policies(base,g,z["sp"],z["native"],h,info,pairs,z):
            if not diagnosis.chosen(name):
                continue
            positive = contains(truth,keys)
            if (int(positive.sum()),int((~positive).sum()))!=expected.pop((*condition,name)):
                raise ValueError("R332 identity")
            ix = np.searchsorted(proposals,keys)
            for value,use in ((True,ix[positive]),(False,ix[~positive])):
                for (domain,cut,label),one in first.items():
                    two = second[domain,cut,label]
                    yield (name,value,domain,cut,label),np.array([
                       len(use),np.sum(one[use]|two[use]),np.sum(one[use]&two[use])],np.int64)


def run(dest):
    job.probe.validate()
    dest.mkdir()
    stamp = source(SOURCE)
    source(STUDY)
    if stamp["code"]!=digest(job.__file__) or stamp["method"]!=digest(job.probe.__file__):
        raise ValueError("Unpinned R335")
    expected = {(r["stage"],r["condition"],int(r["seed"]),r["experiment"]):
            tuple(int(r[k]) for k in ("d_tp","d_fp")) for r in rows(STUDY/"cases.tsv")
            if diagnosis.chosen(r["experiment"])}
    if len(expected)!=882:
        raise ValueError("Incomplete control")
    summed,clock = Counter(),{}
    for stage,folder,row in job.study.trial.sim_cases():
        label = f"{stage}_{row['condition']}_{row['seed']}"
        with timed(clock,label):
            _,arms,sp,_,h,truth = job.study.trial.simulated(row,stage,folder)
            p = SOURCE/(label+".npz")
            if ("phy" in arms)!=p.exists():
                raise ValueError("Missing evidence")
            if "phy" not in arms:
                continue
            z = dict(np.load(p))
            if not np.array_equal(sp,z["sp"]) or not np.array_equal(arms["phy"][0],z["primary"]):
                raise ValueError("Unmatched control")
            meta = stage,row["condition"],int(row["seed"])
            for key,data in evaluate(z,h,truth,expected,meta):
                summed[(stage,*key)]+=data
    if expected:
        raise ValueError("Unreproduced exposures")
    stats = [dict(stage=stage,experiment=name,ortholog=good,domain=d,threshold=c,
            alternative=s,total=n,one_or_more=a,both=b)
        for (stage,name,good,d,c,s),(n,a,b) in sorted(summed.items())]
    table(dest/"rivals.tsv",stats)
    write(dest/"verified.json",dict(dataset="exposed",job=os.environ["SLURM_JOB_ID"],clock=clock,
           source=digest(SOURCE/"verified.json"),code=digest(__file__),
           files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1])
