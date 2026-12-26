"""R187. Development-exposed simulated orthology under R186 additions, verified vs R133."""
import os
import sys
import numpy as np
import orthohmm.orthohmm
import leidenalg._c_leiden
import spaced_bridge as model
import spaced_search as search
import screen_risk as trial
from common import REC, WORKING, digest, read, timed, write, task_cpus
from reference import contains
from report import table
from family_space import compact, admissible
from panel import rows
from rescue_search import stack
from scope import composition
from sim_replay import SpeciesSequences
from sparse_search import representatives
from stress_cli import validate
from checkpoints import CHECKPOINTS


def baseline(mode):
    index=("seq","phy").index(mode)
    return CHECKPOINTS["R134-supported"][index][1]


def codes(n,x,y):
    return x.astype(np.int64)*n+y


def nonredundant(n,initial,extra):
    k=codes(n,*initial[:2])
    v=codes(n,*extra[:2])
    shared,ia,ib=np.intersect1d(k,v,return_indices=True)
    if not np.array_equal(initial[2][ia],extra[2][ib]):
        raise ValueError("HMM drift between channels")
    keep=np.ones(len(v),bool)
    keep[ib]=False
    return tuple(piece[keep] for piece in extra)


def inputs(root,seq,sp,lengths):
    names,tax,x,y,s=trial.load_accuracy_checkpoint(root/"out"/WORKING/"high_sensitivity_checkpoint")
    if not np.array_equal(sp,tax):
        raise ValueError("Species mismatch")
    ids={v:i for i,v in enumerate(names)}
    targets=[SpeciesSequences.from_fasta(p,p.name) for p in sorted((root/"input").iterdir())]
    db=stack(targets)
    order=np.argsort([ids[g] for g in db.ids])
    offsets=db.offsets[order]
    if not np.array_equal(lengths,db.lengths[order]):
        raise ValueError("Changed length")
    genes,rank,masks=representatives(seq,sp,lengths,3)
    qr=search.reduced(db)
    initial=x,y,s
    old=[]
    new=[]
    for t in targets:
        target=np.array([ids[g] for g in t.ids],np.int32)
        tax=int(sp[target[0]])
        use=(masks[:,tax//64] & (np.uint64(1)<<np.uint64(tax%64)))==0
        g=genes[use]
        if not len(g):
            continue
        q=SpeciesSequences("rep",range(len(g)),db.flat_sequences,offsets[g],lengths[g])
        picks=search.rank(q,qr,t,task_cpus(),REC/"spaced1.so")
        for dest,h in ((old,search.secondary.search_missing(q,t,"BLOSUM62",task_cpus(),reduced_codes=qr)),
                       (new,search.search(q,t,picks,task_cpus()))):
            sig=h.evalues<1e-4
            a=h.query_indices[sig]
            dest.append((g[a],target[h.target_indices[sig]],h.scores[sig],picks[a,2],h.evalues[sig]))
    batches=[tuple(np.concatenate(v) for v in zip(*p)) if p else
             tuple(np.empty(0,dtype=k) for k in (np.int32,np.int32,float,np.int32,float))
             for p in (old,new)]
    second=nonredundant(len(sp),initial,batches[0][:3])
    distinct=nonredundant(len(sp),second,nonredundant(len(sp),initial,batches[1]))
    hit=dict(zip(("x","y","score","span","e"),distinct))
    hit["gap"],hit["reciprocal"]=model.margins(sp,(initial,second,distinct[:3]))
    return hit,[initial,second]


def evaluate(mode,stage,row,calls,truth,g,sp,sizes,masks,f,expected):
    baseline=trial.summary(calls,truth)
    if any(baseline[k]!=expected[k] for k in ("tp","fp","fn")):
        raise ValueError("R133 mismatch: "+mode+" "+str(row["seed"]))
    for variant,take,dual in model.policies(f):
        new,changed,extra,joins=model.assemble(f,take,dual,g,sizes,masks)
        add=trial.extra_pairs(len(g),g,new,sp,np.flatnonzero(changed))
        if len(add)!=extra:
            raise ValueError("Inconsistent closure")
        # Some uncertain pre-existing native pairs can span root groups.
        add=add[~contains(calls,add)]
        tp=int(contains(truth,add).sum())
        result=trial.summary(np.sort(np.r_[calls,add]),truth)
        if result["tp"]-baseline["tp"]!=tp or result["fp"]-baseline["fp"]!=len(add)-tp:
            raise ValueError("Non-additive change")
        yield dict(stage=stage,condition=row["condition"],seed=row["seed"],mode=mode,experiment=variant,
                   additions=len(add),joins=joins,**result,
                   **{"d_"+k:v-baseline[k] for k,v in result.items()})


def case(stage,folder,row,expected):
    pre,arms,sp,lengths,h,truth=trial.simulated(row,stage,folder)
    root=folder/f"{row['condition']}_{row['seed']}"/"seq"
    hit,prior=inputs(root,pre,sp,lengths)
    h2=trial.rec.evidence.leaders(sp,*prior)
    if any(not np.array_equal(a,b) for a,b in zip(h,h2)):
        raise ValueError("Different secondary ranking")
    for mode,(primary,can,_,native) in arms.items():
        plan=trial.rec.RecoveryPlan.prepare(sp,pre,can,lengths,h,phylogenetic=mode=="phy")
        combined,_=plan.recover(primary)
        if mode=="seq":
            g=compact(trial.cores.separate_cores(combined,sp,h))
            calls=trial.closure(g,sp)
        else:
            g=compact(combined)
            calls=np.sort(np.r_[native,trial.extra_pairs(len(g),primary,g,sp,np.arange(len(g)))])
        sizes,_,_,masks=composition(g,sp)
        allowed=admissible(g,pre,can,primary)
        f=model.features(sp,g,allowed,masks,sizes,lengths,hit,prior)
        ref=expected.pop((stage,row["condition"],int(row["seed"]),mode))
        yield from evaluate(mode,stage,row,calls,truth,g,sp,sizes,masks,f,ref)


def run(dest):
    validate()
    prev=REC/"results/R133-dev"
    if digest(prev/"scores.tsv")!=read(prev/"verified.json")["files"]["scores.tsv"]:
        raise ValueError("Changed controls")
    expected={(r["stage"],r["condition"],int(r["seed"]),r["mode"]):{v:int(r[v]) for v in ("tp","fp","fn")}
              for r in rows(prev/"scores.tsv") if r["experiment"]==baseline(r["mode"])}
    if len(expected)!=203:
        raise ValueError("Wrong number of exposed controls")
    dest.mkdir()
    data=[]
    clock={}
    for stage,folder,row in trial.sim_cases():
        if stage not in ("dev","validation"):
            raise ValueError("Exposed cases only")
        with timed(clock,f"{stage}_{row['condition']}_{row['seed']}"):
            data.extend(case(stage,folder,row,expected))
    if expected or len(clock)!=105 or len(data)!=203*36:
        raise ValueError("Incomplete simulated panel")
    table(dest/"cases.tsv",data)
    write(dest/"verified.json",dict(dataset="dev",job=os.environ["SLURM_JOB_ID"],clock=clock,
          source=digest(__file__),driver=digest(search.__file__),method=digest(model.__file__),
          lib=digest(REC/"spaced1.so"),files={"cases.tsv":digest(dest/"cases.tsv")}))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1])
