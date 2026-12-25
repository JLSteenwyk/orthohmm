"""R049. Paired development-only mechanism screens. Final assessments require fresh CLI runs."""
import argparse
from collections import defaultdict
import os
from pathlib import Path
from types import SimpleNamespace

import numpy as np
from orthohmm.accuracy import load_accuracy_checkpoint
from orthohmm.search.secondary import search_missing
from orthohmm.phylogeny import parse_species_tree
from orthohmm import phylogeny_pipeline as pp

from common import REC,WORKING,PHY,read,write,digest,task_cpus,labels,read_groups,timed
from reference import packed,native_pairs,contains
from reroot_guard import guarded
from report import table
from scores import group_stats
from scope import composition
from screen_sparse import tests,new_edges
from screen_support import coalesce
from adaptive_join import designs,features,adaptive
from sparse_search import representatives,remainder
from rescue_search import SpeciesSequences,stack
from sim_cli import ARCHIVE,sim,case_inputs


def closure(groups,sp):
    if groups.size>10000:
        raise ValueError("Small development data only")
    x,y=np.nonzero(np.triu((groups[:,None]==groups)&(sp[:,None]!=sp),1))
    return x*len(groups)+y


def summary(pred,truth):
    if len(pred)>1 and not (np.diff(pred)>0).all():
        raise ValueError("Non-unique calls")
    tp=int(contains(pred,truth).sum())
    return dict(tp=tp,fp=len(pred)-tp,fn=len(truth)-tp,precision=tp/len(pred) if len(pred) else 0.,
                recall=tp/len(truth),f1=2*tp/(len(pred)+len(truth)))


def tree_variants(output,genes,sp,can,phy,keys):
    phylogeny=output/"out"/PHY
    w=output/"out"/WORKING
    files=sorted(p.name for p in (output/"input").iterdir())
    tree=parse_species_tree(phylogeny/"species_tree.rooted.nwk",files).tree
    _,species=pp._load_sequence_data(str(output/"input"),files)
    clusters=pp._read_clusters(w/"phylogeny_candidate_superfamilies.txt")
    constraints=defaultdict(list)
    for c in read(w/"phylogeny_candidate_merges.json"):
        constraints[can[genes[c["source_genes"][0]]]].append(c)
    modes=("control","midpoint","min_variance")
    extra=defaultdict(set)
    dropped=defaultdict(set)
    n=len(genes)
    for i,group in enumerate(clusters):
        if not pp.family_requires_reconciliation(group,species):
            continue
        name=f"Family{i:07d}"
        raw=(phylogeny/"gene_trees"/(name+".raw.nwk")).read_text()
        for mode in modes:
            r=guarded(name,raw,group,species,tree,None,constraints.get(i,()),mode)
            component={genes[g]:j for j,block in enumerate(r.root_groups) for g in block}
            groups={frozenset(g) for g in r.root_groups}
            pred=set()
            for a,b,c in r.ortholog_pair_confidence:
                x,y=sorted((genes[a],genes[b]))
                if component[x]==component[y]:
                    pred.add(x*n+y)
            if mode=="control":
                baseline,partition=pred,groups
                g=np.array(list(component))
                ids=np.array(list(component.values()))
                if not np.array_equal(phy[g,None]==phy[g],ids[:,None]==ids):
                    raise ValueError("Control partition mismatch")
                if not baseline.issubset(set(keys.tolist())):
                    raise ValueError("Control call mismatch")
                continue
            gains={p for p in pred-baseline if phy[p//n]==phy[p%n]}
            lost={p for p in baseline-pred if component[p//n]==component[p%n]}
            extra[mode+"_add"].update(gains)
            extra[mode+"_inside"].update(gains)
            dropped[mode+"_inside"].update(lost)
            if groups==partition:
                extra[mode+"_equal"].update(gains)
                dropped[mode+"_equal"].update(lost)
    cases={"original":keys}
    for mode in modes[1:]:
        for suffix in ("_add","_inside","_equal"):
            name=mode+suffix
            cases[name]=np.array(sorted((set(keys.tolist())-dropped[name])|extra[name]),np.int64)
    return cases


def supplement(inputs,ids,sp,seq,hits):
    targets=[SpeciesSequences.from_fasta(f,f.name) for f in sorted(inputs.iterdir())]
    db=stack(targets)
    n=len(ids)
    raw=np.argsort([ids[g] for g in db.ids])
    offsets,lengths=db.offsets[raw],db.lengths[raw]
    g,k,mask=representatives(seq,sp,lengths,3)
    b,j,more=remainder(seq,seq,sp,lengths,3)
    g,k,mask=np.r_[g,b],np.r_[k,j],np.vstack((mask,more))
    known=np.sort(hits[0].astype(np.int64)*n+hits[1])
    parts=[]
    for t in targets:
        target=np.array([ids[g] for g in t.ids],np.int32)
        taxon=int(sp[target[0]])
        use=(mask[:,taxon//64]&(np.uint64(1)<<np.uint64(taxon%64)))==0
        query=g[use]
        q=SpeciesSequences("secondary",range(len(query)),db.flat_sequences,offsets[query],lengths[query])
        result=search_missing(q,t,"BLOSUM62",task_cpus())
        x,y=query[result.query_indices],target[result.target_indices]
        keep=(result.evalues<1e-4)&~contains(known,x.astype(np.int64)*n+y)
        parts.append((x[keep],y[keep],result.scores[keep],k[use][result.query_indices[keep]]))
    extra=[np.concatenate(p) for p in zip(*parts)]
    return lengths,extra


def case(row,base,dest):
    name,truth,records,owners,species=case_inputs(row,"dev")
    folder=base/name
    root=folder/"seq"
    names,sp,x,y,s=load_accuracy_checkpoint(root/"out"/WORKING/"high_sensitivity_checkpoint")
    sp=np.asarray(sp)
    hits=tuple(np.asarray(a) for a in (x,y,s))
    ids={g:i for i,g in enumerate(names)}
    if set(ids)!=set(owners) or len(ids)!=len(names):
        raise ValueError("Changed ID space")
    for r in records:
        if digest(root/"input"/Path(r["absolute_path"]).name)!=r["sha256"]:
            raise ValueError("Changed FASTA")
    truth_keys=np.array(sorted(min(ids[a],ids[b])*len(ids)+max(ids[a],ids[b])
                               for a,b in truth["ortholog_pairs"]),np.int64)
    seq=labels(read_groups(root/"out/orthohmm_orthogroups.txt",ids,named=True),len(ids))
    arms={"seq":(seq,seq,{"original":closure(seq,sp)})}
    phy=folder/"phy"
    if read(folder/"phy.json")["status"]=="complete":
        can=labels(read_groups(phy/"out"/WORKING/"phylogeny_candidate_superfamilies.txt",ids),len(ids))
        groups=labels(read_groups(phy/"out/orthohmm_orthogroups.txt",ids,named=True),len(ids))
        native=native_pairs(phy/"out"/PHY/"orthohmm_pairwise_orthologs.tsv",ids,sp)
        arms["phy"]=groups,can,tree_variants(phy,ids,sp,can,groups,native)
    if len(np.unique(sp))>=10 or np.bincount(seq).max()>=70:
        raise ValueError("Large-copy eligibility requires an additional pre-split trace")
    lengths,extra=supplement(root/"input",ids,sp,seq,hits)
    np.savez(dest/(name+".npz"),x=extra[0],y=extra[1],score=extra[2],rank=extra[3])
    rates=[]
    for mode,(groups,can,calls) in arms.items():
        check=read(folder/(mode+".json"))
        measured=summary(calls["original"],truth_keys)
        if any(measured[k]!=check[k] for k in measured):
            raise ValueError("Different control score")
        size,rich,high,mask=composition(groups,sp)
        previous=closure(groups,sp)
        for amount in (0,3,5):
            use=extra[-1]<amount
            h=tuple(np.r_[a,b[use]] for a,b in zip(hits,extra[:3]))
            data=new_edges(SimpleNamespace(sp=sp),groups,groups,can,h,mode)
            results={}
            if amount==0:
                results["none"]=groups
            for policy in tests():
                if policy.name not in {"either_strong","margin_similar","either_matched","margin_matched",
                          "either_base","margin_base","either_many","margin_selected","mutual_matched"}:
                    continue
                results[policy.name]=coalesce(groups,mask,size,rich,data,lengths,policy)[0]
            if mode=="phy":
                view=features(groups,size,rich,high,data,lengths)
                for policy in designs():
                    if policy.name in {"average_ordinary_matched","leaf_ordinary_matched",
                            "single_ordinary_similar","single_ordinary_peers","two_ordinary_matched"}:
                        results[policy.name]=adaptive(groups,mask,size,data,view,policy)[0]
            for label,new in results.items():
                extra_pairs=np.setdiff1d(closure(new,sp),previous,assume_unique=True)
                for rooting,old in calls.items():
                    result=summary(np.union1d(old,extra_pairs),truth_keys)
                    rates.append(dict(seed=row["seed"],condition=row["condition"],mode=mode,
                         experiment=f"{amount}:{label}:{rooting}",**result,
                         **{"d_"+k:result[k]-v for k,v in measured.items()}))
    return rates


def run(base,dest,clock):
    manifest=read(base/"verified.json")
    if manifest["stage"]!="dev" or digest(base/"scores.tsv")!=manifest["files"]["scores.tsv"]:
        raise ValueError("Not a complete development run")
    records=read(base/"inputs.json")
    rows=sim.cases(ARCHIVE)[records["start"]:records["end"]]
    data=[]
    for row in rows:
        with timed(clock,f"{row['condition']}_{row['seed']}"):
            data.extend(case(row,base,dest))
    table(dest/"scores.tsv",data)
    write(dest/"verified.json",dict(stage="dev",source=base.name,job=os.environ["SLURM_JOB_ID"],
          code=digest(__file__),clock=clock,files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("source")
    p.add_argument("run")
    args=p.parse_args()
    dest=REC/f"results/{args.run}"
    dest.mkdir(parents=True)
    run(REC/f"results/{args.source}",dest,{})
