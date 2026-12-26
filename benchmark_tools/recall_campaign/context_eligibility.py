"""R369. Count partial-family opportunities before any species-tree success conditioning."""
import os
import sys
import numpy as np

import context_transfer as selected
from common import HERE,REC,WORKING,digest,labels,read,read_groups,timed,write
from panel import rows
from report import table


def opportunities(root,work):
    basis = root/"out"/WORKING
    names,sp,*hits = selected.prior.trial.load_accuracy_checkpoint(basis/"high_sensitivity_checkpoint")
    sp = np.asarray(sp,np.int32)
    ids = {k:i for i,k in enumerate(names)}
    can = labels(read_groups(basis/"phylogeny_candidate_superfamilies.txt",ids),len(names))
    (work/"out"/WORKING).mkdir(parents=True)
    (work/"metrics.json").symlink_to(root/"metrics.json")
    (work/"out"/WORKING/"orthohmm_edges.txt").symlink_to(basis/"orthohmm_edges.txt")
    pre,seq = selected.prior.primary(work,names,sp,hits)
    groups,notes = selected.tree.select(pre,can,sp)
    isolated = np.bincount(can)[can]==1
    raw = np.bincount(pre)
    fragment = isolated&(raw[pre]>1)
    refined = np.bincount(seq)[seq]==1
    large = raw[raw>=150]
    np.savez_compressed(work/"primary.npz",pre=pre,sequence=seq,can=can)
    return dict(taxa=len(np.unique(sp)),genes=len(pre),largest=int(max(raw)),
        n150=len(large),genes150=int(large.sum()),free=int(isolated.sum()),fragment=int(fragment.sum()),
        isolated_after_refinement=int((fragment&refined).sum()),eligible=len(groups),
        candidates=sum(map(len,groups)),unchanged=sum(r["disposition"]=="unchanged" for r in notes),
        over=sum(r["disposition"]=="over_limit" for r in notes),sha256=digest(work/"primary.npz"))


def run(dest):
    selected.validate()
    dest.mkdir()
    clock,records = {},[]
    expected = {f"{r['condition']}_{r['seed']}":r for r in rows(HERE/"R366b_attempts.tsv")}
    actual = {f"{r['condition']}_{r['seed']}":r for r in rows(HERE/"R366b_scores.tsv")
              if r["endpoint"]=="native"}
    for stage,case,folder in selected.inputs():
        r = expected.pop(case)
        if r["stage"]!=stage or r["source"]!=digest(folder/"status.json"):
            raise ValueError("Different attempt")
        with timed(clock,case):
            values = opportunities(folder,dest/case)
            if r["status"]=="complete":
                a = actual.pop(case)
                if int(a["parents"])!=values["eligible"] or int(a["proteins"])!=values["genes"]:
                    raise ValueError("Wrong opportunity count")
            records.append(dict(stage=stage,case=case,condition=r["condition"],seed=r["seed"],
                                status=r["status"],**values))
    if actual or expected or len(records)!=140:
        raise ValueError("Missing attempts")
    table(dest/"opportunities.tsv",records)
    write(dest/"verified.json",dict(dataset="exposed",job=os.environ["SLURM_JOB_ID"],clock=clock,
          code=digest(__file__),parent=digest(selected.__file__),
          files={"opportunities.tsv":digest(dest/"opportunities.tsv")}))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1])
