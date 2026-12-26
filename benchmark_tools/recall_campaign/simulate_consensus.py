"""R250. Transfer of the fixed profile-consensus arm on exposure-only small simulations."""
import os
import sys

import numpy as np
from numba import set_num_threads
from Bio import Phylo

from profile_trial import verify,bank
from profile_nominate import nominate
from profile_columns import LIB,score
from profile_window import pair_features
from profile_link import predictions
from check_secondary import SpeciesSequences,stack
from simulate_combined import families,membership_score,differences
from teacher_evidence import domains
from graft import ancestral_table
from common import REC,WORKING,PHY,read,digest,write,timed,task_cpus
from panel import rows
from report import table
from orthohmm import phylogeny_pipeline as pipeline
import screen_risk as trial

POLICY = "either_seq_disjoint_margin"


def data(names,folder):
    ids = {g:i for i,g in enumerate(names)}
    inputs = sorted((folder/"input").iterdir())
    genes = stack([SpeciesSequences.from_fasta(f,f.name) for f in inputs])
    order = np.array([ids[k] for k in genes.ids],np.int32)
    if not np.array_equal(np.sort(order),np.arange(len(names))):
        raise ValueError("Different gene IDs")
    ix = np.argsort(order)
    genes.offsets = genes.offsets[ix]
    genes.lengths = genes.lengths[ix]
    genes.ids = names
    return genes


def profiles(g,sp,db):
    label,clusters,stats = bank.select(g,sp)
    obj = bank.pe.build_cluster_profiles(clusters,db.ids,db,"BLOSUM62",1,
            min_cluster_size=2,gene_to_species=sp,min_species_count=2,sequence_weighting=bank.WEIGHT)
    if len(obj)<2:
        return None,None
    ids,packed = bank.pe._pack_profiles(obj)
    length,offset,emission,consensus,insert,transition = packed
    roots = label[ids]
    eff = np.array([obj[i].effective_sequence_count for i in ids])
    active = dict(source=roots,offset=offset,length=length,seq=consensus,
              effective=eff,transition=transition,background=bank.pe.get_background_freqs("BLOSUM62"),
              **{k:v[roots] for k,v in stats.items()})
    return active,emission


def propose(phy,sp,native,lca,db,clock):
    with timed(clock,"profiles"):
        library,emission = profiles(phy,sp,db)
    unchanged = (phy,np.empty(0,np.int64),0)
    if library is None:
        return unchanged
    z,_ = nominate(library,clock)
    if not len(z["a"]):
        return unchanged
    scores = score(library,emission,z,1,clock)
    stats = pair_features(phy,sp,native,lca,library,z,scores)
    return next((g,k,n) for name,g,k,n,_ in predictions(phy,stats) if name==POLICY)


def simulate(stage,base,row,expected):
    pre,arms,sp,lengths,h,truth = trial.simulated(row,stage,base)
    if "phy" not in arms:
        return [],{}
    phy,can,_,orig = arms["phy"]
    if domains(pre,can,sp)[1].any():
        raise ValueError("Unexpected split family")
    g,_ = trial.rec.RecoveryPlan.prepare(sp,pre,can,lengths,h,phylogenetic=True).recover(phy)
    added = trial.extra_pairs(len(sp),phy,g,sp,np.arange(len(g)))
    prior = np.sort(np.r_[orig,added])
    before = trial.summary(prior,truth)
    key = stage,row["condition"],int(row["seed"])
    if tuple(before[k] for k in ("tp","fp","fn"))!=expected.pop(key):
        raise ValueError("R133 control changed")
    label,raw,*_ = trial.case_inputs(row,stage)
    folder = base/label
    names = (folder/"seq"/"out"/WORKING/"high_sensitivity_checkpoint"/"gene_names.txt").read_text().splitlines()
    db = data(names,folder/"seq")
    if not np.array_equal(lengths,db.lengths):
        raise ValueError("Gene length or order changed")
    tree = Phylo.read(folder/"phy"/"out"/PHY/"species_tree.rooted.nwk","newick")
    seq = folder/"phy"/"input"
    mapping = pipeline._load_sequence_data(str(seq),sorted(p.name for p in seq.iterdir()))[1]
    lca = ancestral_table(tree,{int(sp[i]):mapping[k] for i,k in enumerate(names)})
    clock = {}
    groups,extra,n = propose(g,sp,prior,lca,db,clock)
    revised = np.sort(np.r_[prior,extra])
    if np.any(groups[revised//len(sp)]!=groups[revised%len(sp)]):
        raise ValueError("Pair outside group")
    f = families(names,raw)
    common = dict(stage=stage,condition=row["condition"],seed=int(row["seed"]),genes=len(sp),
             joins=n,added=len(extra))
    return [dict(**common,endpoint="native",**differences(trial.summary(revised,truth),before)),
            dict(**common,endpoint="ancestral",**differences(membership_score(groups,f),membership_score(g,f)))],clock


def run(dest):
    verify()
    set_num_threads(1)
    if task_cpus()!=1 or digest(LIB)!=read(REC/"results/R229-ob/verified.json")["lib"]:
        raise ValueError("Unexpected resources or kernel")
    dest.mkdir()
    path = REC/"results/R133-dev"
    source = path/"scores.tsv"
    if digest(source)!=read(path/"verified.json")["files"]["scores.tsv"]:
        raise ValueError("Prior simulation control changed")
    expected = {(r["stage"],r["condition"],int(r["seed"])):tuple(int(r[k]) for k in ("tp","fp","fn"))
        for r in rows(source) if r["mode"]=="phy" and r["experiment"]=="few_and_unseen"}
    clock = {}
    results = []
    sub = {}
    for i,(stage,folder,row) in enumerate(trial.sim_cases()):
        if stage not in ("dev","validation"):
            raise ValueError("Unexposed data")
        key = f"{stage}_{row['condition']}_{row['seed']}"
        with timed(clock,key):
            replays,sub[key] = simulate(stage,folder,row,expected)
            results.extend(replays)
    if expected or i+1!=105 or len(results)!=196:
        raise ValueError("Incomplete simulation screen")
    table(dest/"scores.tsv",results)
    verify()
    write(dest/"verified.json",dict(dataset="dev",policy=POLICY,job=os.environ["SLURM_JOB_ID"],
        clock=clock,detail=sub,source=digest(source),code=digest(__file__),
        lib=digest(LIB),files={"scores.tsv":digest(dest/"scores.tsv")}))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1])
