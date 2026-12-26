"""R215. Fresh R138 Phy plus one fixed R211 contrast, scored after prediction."""
import argparse
import os
from unittest.mock import patch

import numpy as np
import orthohmm.orthohmm
import leidenalg._c_leiden
from Bio import Phylo

from combined_panel import ROOT,SEEDS,CHOICE,lock
from combinations_panel import learned,factorial
from common import HERE,REC,PHY,WORKING,digest,labels,read,read_groups,task_cpus,timed,write
from fresh_verify import projected_groups
from graft import ancestral_table
from reference import contains
from report import table
from simulate_combined import trial,event,event_and_group,differences,families,membership_score
from spaced_challenge import recover_primary
from stress_cli import validate,classify_failure
import sim_cli
import teacher_evidence as evidence
import teacher_fit as fit


def transfer(x,teacher,parents,calls):
    """Retain R207's parent split. Abstain when training is impossible."""
    source=parents[teacher]
    if len(np.unique(source))<5 or not (~teacher).any():
        return {}
    train=fit.separate(source)
    known=calls[teacher][train]
    if len(np.unique(known))<2:
        return {}
    scores={}
    for mode in fit.OPTIONS:
        cols=[j for j,v in enumerate(fit.NAMES) if mode!="local" or v not in fit.TOPO]
        data=x[:,cols]
        model=fit.fit(data[teacher][train],known,source[train],mode)
        scores[mode]=model.predict_proba(data[~teacher])[:,1]
    return scores


def learned_step(root,names,ids,sp,pre,seq,can,phy,g,native,lengths,store,hits):
    teachers,free=evidence.domains(pre,can,sp)
    stats=dict(free=int(free.sum()),recipients=0,teacher_parents=0,trained=0)
    original=g,np.empty(0,np.int64),stats
    if not free.any():
        return original
    genes,masks=trial.rec.representatives(seq,sp,lengths)
    extra,_=trial.mt.search(store,ids,sp,genes,masks,"BLOSUM62",1e-4,task_cpus())
    h=trial.rec.evidence.leaders(sp,hits,extra)
    keys=evidence.pairs(pre,can,sp,teachers,free,h)
    a,b=np.divmod(keys,len(g))
    train=teachers[a]
    stats.update(recipients=int((~train).sum()),teacher_parents=len(np.unique(pre[a[train]])))
    if (not np.array_equal(train,teachers[b]) or not np.array_equal(~train,free[a]&free[b])
            or np.intersect1d(pre[a[train]],pre[a[~train]]).size):
        raise ValueError("Recipients not independent")
    prior=contains(native,keys)
    if not np.array_equal(prior[~train],g[a[~train]]==g[b[~train]]):
        raise ValueError("Recipient and native closure differ")
    if not np.any(~train&~prior) or stats["teacher_parents"]<5:
        return original
    state,_=event.setup(root,names,sp,phy)
    species={int(sp[ids[k]]):v for k,v in state[5].items()}
    lca=ancestral_table(Phylo.read(root/"out"/PHY/"species_tree.rooted.nwk","newick"),species)
    x=evidence.describe(keys,sp,h,lengths,lca)
    if not np.isfinite(x).all():
        raise ValueError("Invalid features")
    scores=transfer(x,train,pre[a],prior)
    if not scores:
        return original
    stats["trained"]=1
    adjusted,links=learned(g,sp,dict(pairs=keys[~train],prior=prior[~train],**scores))
    np.savez(root/"forecast.npz",pairs=keys[~train],prior=prior[~train],**scores)
    return adjusted,links,stats


def predict(root):
    out=root/"out"
    names,sp,*hits=trial.load_accuracy_checkpoint(out/WORKING/"high_sensitivity_checkpoint")
    sp=np.array(sp,np.int32)
    ids={v:i for i,v in enumerate(names)}
    n=len(ids)
    if n!=len(names) or len(np.unique(sp))!=16:
        raise ValueError("Input taxon or gene count")
    store=trial.SequenceStore.from_fasta_directory(root/"input",sorted(f.name for f in (root/"input").iterdir()))
    lengths=np.zeros(n,np.int32)
    for _,name,size in store.get_gene_lengths():
        lengths[ids[name]]=size
    if np.any(lengths==0):
        raise ValueError("Missing length")
    pre,seq=recover_primary(root,names,sp,hits)
    can=labels(read_groups(out/WORKING/"phylogeny_candidate_superfamilies.txt",ids),n)
    g=projected_groups(root,ids)
    native=trial.native_pairs(out/PHY/"orthohmm_pairwise_orthologs.tsv",ids,sp)
    _,phy=np.unique(g.astype(np.int64)*n+can,return_inverse=True)
    m,t=event_and_group(root,names,sp,phy,native,pre,seq,can,g,lengths,hits)
    l,links,details=learned_step(root,names,ids,sp,pre,seq,can,phy,g,native,lengths,store,hits)
    (new,extra),=((v,k) for key,v,k in factorial(g,m,l,links,t) if key==CHOICE)
    a,b=np.divmod(extra,n)
    if (np.any(new[a]!=new[b]) or np.any(sp[a]==sp[b]) or contains(native,extra).any()
            or np.any(np.diff(extra)<=0)):
        raise ValueError("Invalid pair")
    projection=root/"projection.npz"
    np.savez(projection,names=np.array(names),pre=pre,sequence=seq,candidate=can,root=phy,
             original=g,final=new,native=native,m=m,l=l,links=links,events=t)
    metrics=dict(experiment=CHOICE,genes=n,**details,m_joins=len(np.unique(g))-len(np.unique(m)),
                 l_joins=len(np.unique(g))-len(np.unique(l)),l_add=len(links),t_add=len(t),
                 projection=digest(projection))
    return names,ids,native,np.sort(np.r_[native,extra]),g,new,metrics


def score(predicted,prepared,control):
    names,ids,native,calls,g,new,metrics=predicted
    n=len(names)
    _,truth,_,owners,_=prepared
    if set(ids)!=set(owners):
        raise ValueError("Unexpected genes")
    keys=np.array(sorted(min(ids[a],ids[b])*n+max(ids[a],ids[b]) for a,b in truth["ortholog_pairs"]),np.int64)
    baseline=trial.summary(native,keys)
    if any(control[k]!=baseline[k] for k in ("tp","fp","fn")):
        raise ValueError("Control disagrees with native scorer")
    f=families(names,truth)
    return [dict(**metrics,endpoint="native",**differences(trial.summary(calls,keys),baseline)),
            dict(**metrics,endpoint="ancestral",**differences(membership_score(new,f),membership_score(g,f)))]


def challenge(sha):
    target=ROOT/"target.json"
    binding=ROOT/"binding.json"
    manifest=ROOT/"verified.json"
    info=read(binding)
    data=read(manifest)
    if (digest(target)!=sha or read(target)!=dict(method=lock(),generator=digest(HERE/"combined_panel.py"),
                   panel=digest(binding)) or info["verified"]!=digest(manifest) or info["choice"]!=CHOICE
            or info["source"]!=digest(HERE/"stress_spaced.py") or info["generator"]!=digest(HERE/"stress_panel.py")
            or len(data["history"])!=10 or len(data["datasets"])!=20
            or {(r["seed"],r["condition"]) for r in data["datasets"]}!=
               {(seed,c) for seed in SEEDS for c in ("turnover","divergent_turnover")}):
        raise ValueError("Invalid challenge")
    return data["datasets"]


def execute(label,index,sha):
    if task_cpus()!=4:
        raise ValueError("Require four physical CPUs")
    cores=sim_cli.sim.pin_cores(4)
    build=validate()
    data=challenge(sha)
    dest=REC/f"results/{label}-p{index}"
    dest.mkdir()
    job=os.environ["SLURM_JOB_ID"]
    write(dest/"inputs.json",dict(index=index,choice=CHOICE,sha=sha,cpus=cores,job=job,
           source=digest(__file__),scoring=digest(HERE/"simulate_combined.py"),
           replay=digest(HERE/"spaced_challenge.py"),cli=digest(sim_cli.__file__)))
    clock={}
    results=[]
    attempts=[]
    fallback=sim_cli.sim.failure
    with patch.object(sim_cli.sim,"failure",lambda status,log: classify_failure(status,log,fallback)):
        for row in data[index::4]:
            key=dict(condition=row["condition"],seed=row["seed"])
            prepared=sim_cli.case_inputs(row,ROOT.name)
            root=dest/prepared[0]
            with timed(clock,"phy_"+prepared[0]):
                control=sim_cli.run_arm(root,"phy",prepared,build)
                attempts.append(dict(**key,**control))
                write(root/"status.json",attempts[-1])
            print(prepared[0],control["status"],flush=True)
            if control["status"]!="complete":
                continue
            with timed(clock,"contrast_"+prepared[0]):
                output=predict(root)
            with timed(clock,"score_"+prepared[0]):
                results.extend(dict(**key,**r) for r in score(output,prepared,control))
    validate()
    challenge(sha)
    table(dest/"attempts.tsv",attempts)
    if results:
        table(dest/"scores.tsv",results)
    write(dest/"verified.json",dict(dataset=f"p{index}",job=job,clock=clock,
           files={p.name:digest(p) for p in dest.iterdir() if p.is_file()}))


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("index",type=int,choices=range(4))
    parser.add_argument("sha")
    parser.add_argument("--label",default="R215")
    args=parser.parse_args()
    execute(args.label,args.index,args.sha)
