"""R349. Restore the complete original parent in a shadow alignment, without labels."""
from types import SimpleNamespace
import sys

import numpy as np
import tree_experiment as original
from common import REC,WORKING,digest,frozen,labels,read,read_groups,verify,timed,write
from report import table

LIMIT = 1000


def inputs(name):
    out = frozen(name)/"out"
    head = out/WORKING/"high_sensitivity_checkpoint"
    names = (head/"gene_names.txt").read_text().splitlines()
    ids = {v:i for i,v in enumerate(names)}
    sp = np.load(head/"gene_to_species.npy")
    if len(names)!=len(ids) or len(names)!=len(sp):
        raise ValueError("Bad gene universe")
    records = out/WORKING/"phylogeny_candidate_superfamilies.txt"
    can = labels(read_groups(records,ids),len(names))
    case = REC/f"results/R001-{name}"
    p = case/"pre_refine.npy"
    if read(case/"replay.json")["files"][p.name]!=digest(p):
        raise ValueError("Changed parent")
    pre = np.load(p)
    return SimpleNamespace(name=name,n=len(names),ids=ids,sp=sp,names=names,out=out,
           pre=pre,can=can,source=dict(pre=digest(p),can=digest(records),order=digest(head/"gene_names.txt")))


def select(pre,can,sp,limit=LIMIT):
    if np.any(pre<0) or np.any(can<0) or not (len(pre)==len(can)==len(sp)):
        raise ValueError("Bad partition")
    isolated = np.bincount(can)[can]==1
    size = np.bincount(pre)
    count = np.bincount(pre[isolated],minlength=len(size))
    order = np.argsort(pre,kind="stable")
    start = np.r_[0,np.cumsum(size)]
    records,notes = [],[]
    for i in np.flatnonzero(count>=2):
        genes = order[start[i]:start[i+1]]
        taxa = len(np.unique(sp[genes]))
        label = "admitted"
        if taxa<2:
            label = "mono"
        elif size[i]>limit:
            label = "over_limit"
        elif count[i]==size[i]:
            label = "unchanged"
        notes.append(dict(parent=i,size=size[i],taxa=taxa,isolated=count[i],context=size[i]-count[i],
                          disposition=label,index=len(records) if label=="admitted" else None))
        if label=="admitted":
            records.append(genes.tolist())
    if sum(len(v) for v in records)!=len({a for part in records for a in part}):
        raise ValueError("Overlapping parent")
    return records,notes


def run(name,dest):
    build = verify()
    clock = {}
    with timed(clock,"inputs"):
        d = inputs(name)
        records,notes = select(d.pre,d.can,d.sp)
        print(name,len(records),sum(len(x) for x in records),flush=True)
    original.run(d,dest,records,"famsa","FastTree","full_context_partial:2..1000",clock)
    receipt = read(dest/"verified.json")
    if (receipt["stats"]["n_cached"] or receipt["stats"]["n_families"]!=len(records)
            or read(dest/"records.json")!=records or verify()!=build):
        raise ValueError("Not a complete fresh reconstruction")
    table(dest/"parents.tsv",notes)
    write(dest/"binding.json",dict(method=digest(__file__),driver=digest(original.__file__),
          receipt=digest(dest/"verified.json"),parents=digest(dest/"parents.tsv"),build=build,source=d.source))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
