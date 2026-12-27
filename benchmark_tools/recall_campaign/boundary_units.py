"""R678. Export label-free scoring units sufficient to check opportunity bounds."""
import os
import sys
import numpy as np

from common import HERE,REC,WORKING,digest,labels,read,read_groups,task_cpus,write
from endpoint_tables import keyed
from limit_check import Dataset,accessible,counts,parse,scores,supporting
from panel import rows
from report import table


def inputs(ds):
    d = Dataset(ds)
    ledger, = (r for r in rows(HERE/"R222_ledger.tsv") if r["dataset"]==ds and r["mode"]=="phy")
    g,keys,proof = parse(d,"phy",ledger)
    parent = REC/("production" if ds=="qfo" else "confirmation")/f"{ledger['experiment']}-{ds}-phy"
    source = parent/"out"/WORKING/"phylogeny_candidate_superfamilies.txt"
    pre = REC/f"results/R001-{ds}/pre_refine.npy"
    calibrated = REC/f"results/R543-{ds}/roster.npz"
    proof.update(candidate=digest(source),pre=digest(pre),calibrated=digest(calibrated))
    if (proof["candidate"]!=ledger["candidate"] or proof["pre"]!=read(pre.parent/"replay.json")["files"][pre.name]
            or proof["calibrated"]!=read(calibrated.parent/"verified.json")["files"][calibrated.name]):
        raise ValueError("Unexpected partition")
    can = labels(read_groups(source,d.ids),d.n)
    both = accessible(can,g)
    early = accessible(both,np.load(pre,allow_pickle=False))
    with np.load(calibrated,allow_pickle=False) as f:
        edges = f["block"]
    partitions = dict(none=np.arange(d.n),membership=g,candidate=can,closure=both,
                      pre_closure=early,calibrated_closure=accessible(both,edges),
                      all_internal=accessible(early,edges),all_eligible=np.zeros(d.n,dtype=int))
    return d,keys,partitions,proof


def units(ref,keys,partitions,expected):
    g = partitions["membership"]
    obs,fp = supporting(ref,g,keys)
    if np.any(obs & ~ref.eligible):
        raise ValueError("Unsupported reference calls")
    misses = ref.eligible & ref.positive & ~obs
    base = counts(ref,obs,fp)
    gains = []
    for layer,group in partitions.items():
        add = misses & (group[ref.x]==group[ref.y])
        z = expected[layer,ref.name]
        raw = counts(ref,obs|add,fp)
        p,r,f = scores(ref.name,raw)
        u,_,w = scores(ref.name,raw,clean=True)
        if (int(add.sum())!=int(z["available"]) or any(abs(float(z[k])-v)>1e-13 for k,v in
                zip(("retain_p","recall","retain_f","remove_all_p","remove_all_f"),(p,r,f,u,w)))):
            raise ValueError("Conditional score differs")
        gains.append((layer,[t-s[0] for s,(t,_,_,_) in zip(base,raw,strict=True)]))
    return [dict(endpoint=ref.name,index=j,tp=t,fp=err,fn=fn,divisor=w,**{k:q[j] for k,q in gains})
            for j,(t,err,fn,w) in enumerate(base)]


def run(label):
    ds = label.split("-")[1]
    if task_cpus()!=1:
        raise ValueError("One CPU audit")
    dest = REC/"results"/label
    dest.mkdir()
    d,keys,partitions,proof = inputs(ds)
    bounds = keyed(rows(HERE/"R560b_bounds.tsv"),"layer","endpoint")
    result = [r for ref in d.refs for r in units(ref,keys,partitions,bounds)]
    table(dest/"units.tsv",result)
    write(dest/"verified.json",dict(dataset=ds,job=os.environ["SLURM_JOB_ID"],script=digest(__file__),
        inputs=proof,score=digest(HERE/"limit_check.py"),bounds=digest(HERE/"R560b_bounds.tsv"),
        files={"units.tsv":digest(dest/"units.tsv")}))


if __name__=="__main__":
    run(sys.argv[1])
