"""R225. Aggregate error concentration by candidate block; not a deployable selector."""
import os
import sys

import numpy as np

from flow_compatibility import merge,MODES,validate
from common import REC,digest,timed,write,read
from panel import rows
from reference import Dataset
from report import table
from screen_combine import cache
from screen_inparalogs import addition
from scores import Outcome


def false_blocks(ref,extra,family):
    if not extra:
        return np.empty(0,np.int64)
    if ref.macro:
        which=np.array(sorted(extra),np.int64)
        x,y=ref.x[which],ref.y[which]
    else:
        x,y=np.array([v[-2:] for v in sorted(extra)],np.int64).T
    if np.any(family[x]<0) or np.any(family[x]!=family[y]):
        raise ValueError("Unattributed extra errors")
    return family[x]


def attribution(ref,before,after,family):
    if not before.fp<=after.fp or (before.tp&~after.tp).any():
        raise ValueError("Not an additive contrast")
    added=after.tp&~before.tp
    left=family[ref.x[added]]
    right=family[ref.y[added]]
    if (left<0).any() or (left!=right).any():
        raise ValueError("Unattributed extra recovery")
    errors=false_blocks(ref,after.fp-before.fp,family)
    bins=int(family.max(initial=-1))+1
    tp=np.bincount(left,minlength=bins)
    fp=np.bincount(errors,minlength=bins)
    safe=added.copy()
    safe[added]=fp[left]==0
    clean=Outcome(ref,pred=before.pred|safe,fp=before.fp)
    upper=Outcome(ref,pred=before.pred|added,fp=before.fp)
    return safe,added,dict(added_tp=int(tp.sum()),added_fp=int(fp.sum()),clean_tp=int(safe.sum()),
        clean_blocks=int(((tp>0)&(fp==0)).sum()),mixed_blocks=int(((tp>0)&(fp>0)).sum()),
        wrong_only_blocks=int(((tp==0)&(fp>0)).sum()),max_tp=int(tp.max(initial=0)),
        max_fp=int(fp.max(initial=0)),top5_fp=int(np.sort(fp)[-5:].sum()),
        **{k:after.summary[k] for k in ("precision","recall","f1")},
        clean_dp=clean.score[0]-before.score[0],clean_dr=clean.score[1]-before.score[1],
        clean_df=clean.score[2]-before.score[2],upper_df=upper.score[2]-before.score[2])


def verified_scores(d,id_):
    loc=REC/f"results/{id_}-{d.name}"
    if read(loc/"verified.json")["files"]["scores.tsv"]!=digest(loc/"scores.tsv"):
        raise ValueError("Scores have changed")
    return {(r["experiment"],r["endpoint"]):tuple(float(r[k]) for k in ("precision","recall","f1"))
            for r in rows(loc/"scores.tsv")}


def observations(d,src):
    g=src["groups"]
    for id_ in ("R219","R223"):
        target="R220" if id_=="R219" else "R224"
        scores=verified_scores(d,target)
        z=cache(d,target,"evidence")
        for j,k in enumerate(MODES):
            a=cache(d,id_,k)
            options=[("unassigned",a["keys"],k+"_all")]
            if id_=="R223":
                x,y=np.divmod(a["keys"],d.n)
                options=[("unfiltered",a["keys"][g[x]!=g[y]],None)]
                for policy in ("local","global_ok"):
                    options.append((policy,z["keys"][z[policy][:,j]],policy+"_"+k+"_all"))
            for domain,keys,label in options:
                new,keep,joins=merge(g,keys)
                if not keep.all():
                    raise ValueError("An intact block was over the size cap")
                yield id_,k,domain,new,keys,a["family"],label,scores


def run(d,dest):
    validate()
    dest.mkdir()
    clock={}
    with timed(clock,"inputs"):
        src=cache(d,"R135","phy")
        base=[Outcome(r,pairs=src["keys"]) if r.qfo else Outcome(r,groups=src["groups"]) for r in d.refs]
    with timed(clock,"attribute"):
        totals=[]
        pooling={}
        for run,k,domain,new,keys,family,label,scores in observations(d,src):
            for ref,before in zip(d.refs,base):
                after=addition(ref,before,keys) if ref.qfo else Outcome(ref,groups=new)
                if label and after.score!=scores[label,ref.name]:
                    raise ValueError(f"Wrong replay of {label} {ref.name}")
                clean,all_tp,stats=attribution(ref,before,after,family)
                totals.append(dict(source=run,arm=k,domain=domain,endpoint=ref.name,**stats))
                for kind,mask in (("pair_oracle",all_tp),("zero_extra_error_blocks",clean)):
                    scopes=[run+"_"+domain]
                    if domain!="unfiltered":
                        scopes.append("both_compatible")
                    for which in scopes:
                        code=which,kind,ref.name
                        pooling.setdefault(code,np.zeros_like(mask))
                        pooling[code]|=mask
        table(dest/"concentration.tsv",totals)
        contrasts=[]
        for (which,kind,name),mask in pooling.items():
            old=next(b for b in base if b.ref.name==name)
            hypothetical=Outcome(old.ref,pred=old.pred|mask,fp=old.fp)
            contrasts.append(dict(domain=which,kind=kind,endpoint=name,possible_tp=int(mask.sum()),
                     possible_dr=hypothetical.score[1]-old.score[1],
                     possible_df=hypothetical.score[2]-old.score[2]))
        table(dest/"pool.tsv",contrasts)
    write(dest/"verified.json",dict(dataset=d.name,job=os.environ["SLURM_JOB_ID"],clock=clock,
             code=digest(__file__),files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(Dataset(sys.argv[1]),REC/"results"/sys.argv[2])
