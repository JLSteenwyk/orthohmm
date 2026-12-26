"""R317. Apply the unmodified R314 policy to YGOB only after the R316 held-out gate."""
import sys
from unittest.mock import patch
import numpy as np

import complete_panel as design
import complete_review as review
import complete_stress as method
import complete_bridge as policy
import signed_yeast as assessment
from common import REC,WORKING,digest,equivalent,read,write
from panel import rows
from stress_cli import validate

LOCK = "e170b496a85687566a8f02e0bb024159b298e8c14ce6dda0fd285ad0391f995b"
ROOT = REC/"results/R316b-stress"
PRIOR = REC/"results/R275-ygob"


def passed(data):
    candidates = [r for r in data if r["experiment"]==design.CHOICE]
    conditions = (*design.generator.CONDITIONS,"both")
    return (len(candidates)==9 and
            {(r["metric"],r["condition"]) for r in candidates}==
             {(k,c) for k in ("precision","recall","f1") for c in conditions} and
            all(r["eligible"]=="True" and int(r["seeds"])==10 and float(r["delta"])>=0
                for r in candidates) and
            all(any(int(r[k])>0 for r in candidates) for k in ("bridge_cases","split_cases")))


def lock():
    stamp = read(ROOT/"verified.json")
    if (stamp["target"]!=LOCK or stamp["driver"]!=digest(review.__file__)
         or not passed(rows(assessment.checked(ROOT,"summary.tsv")))):
        raise ValueError("Failed R316 transfer gate")
    design.checked(LOCK)
    return dict(target=LOCK,summary=stamp["files"]["summary.tsv"],policy=design.lock(),
                driver=digest(__file__),evaluation=digest(assessment.__file__))


def predict(root,dest,taxa):
    # The stored pre and primary labels are sufficient to reissue the joint
    # rule. Reference pillars are not read until predictions have been saved.
    dest.mkdir()
    old = method.old
    trial = old.trial
    inputs = read(PRIOR/"verified.json")
    previous = PRIOR/"overlay/projection.npz"
    if (inputs["source"]!=digest(assessment.__file__) or inputs["application"]!=digest(root/"verified.json")
            or inputs["projection"]["projection"]!=digest(previous)):
        raise ValueError("Different R275 source")
    names,sp,*_ = trial.load_accuracy_checkpoint(root/"out"/WORKING/"high_sensitivity_checkpoint")
    ids = {name:i for i,name in enumerate(names)}
    sp = np.asarray(sp,np.int32)
    if len(ids)!=len(names) or not np.array_equal(np.unique(sp),np.arange(taxa)):
        raise ValueError("Different universe")
    store = trial.SequenceStore.from_fasta_directory(root/"input",sorted(p.name for p in (root/"input").iterdir()))
    lengths = np.zeros(len(ids),np.int32)
    for _,gene,v in store.get_gene_lengths():
        lengths[ids[gene]] = v
    with np.load(previous) as p:
        pre,seq,g,bridge = (p[k] for k in ("pre","primary","control","bridge"))
    hits,prior = old.inputs(root,seq,sp,lengths)
    h = trial.rec.evidence.leaders(sp,*prior)
    plan = trial.rec.RecoveryPlan.prepare(sp,pre,seq,lengths,h,phylogenetic=False)
    united,_ = plan.recover(seq)
    if not equivalent(trial.cores.separate_cores(united,sp,h),g):
        raise ValueError("Changed R138")
    size,_,_,masks = old.composition(g,sp)
    f = policy.parent.bridge.features(sp,g,method.admissible(g,pre,seq,seq),masks,size,
                                           lengths,hits,prior)
    comp = policy.components(g,sp,h)
    tests = {tag:(out,info) for tag,out,info in policy.factorial(g,sp,h,f,comp)}
    if not np.array_equal(tests["bridge_unsplit"][0],bridge):
        raise ValueError("Changed R186")
    new,stats = tests[design.CHOICE]
    path = dest/"projection.npz"
    np.savez_compressed(path,control=g,bridge=bridge,complete=new)
    meta = dict(source=inputs["projection"]["projection"],projection=digest(path),
                policy=design.CHOICE,**stats)
    write(dest/"projection.json",meta)
    return names,sp,(g,bridge,new),meta


def run(dest):
    lock()
    with patch.multiple(assessment,CHOICE=design.CHOICE,sealed=lock,method=sys.modules[__name__]):
        assessment.run(dest)


if __name__=="__main__":
    run(REC/"results"/sys.argv[1])
