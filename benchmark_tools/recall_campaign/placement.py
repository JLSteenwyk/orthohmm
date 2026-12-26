"""R107. Pilot extra single-copy, multigene placement markers for disconnected cases."""
import argparse
import os
from pathlib import Path
import shutil
import numpy as np
import orthohmm.orthohmm
from orthohmm import phylogeny_pipeline as pp,recovery_evidence as rec
from orthohmm.accuracy import load_accuracy_checkpoint
import leidenalg._c_leiden
from common import WORK,ARCHIVE,REC,HERE,WORKING,PHY,digest,read,timed,write,task_cpus
from marker_ceiling import components
from panel import rows
from reference import native_pairs
from sim_replay import summary,sim,case_inputs
from report import table


def links(sp,groups,query,target,score,lengths,*,min_links=3):
    """Preserve the candidate families. Only marker *selection* sees the joined groups."""
    label=np.empty(len(sp),int)
    single=[]
    for i,g in enumerate(groups):
        label[g]=i
        single.append(len(set(sp[g]))==len(g))
    parent=components(groups,sp)
    leaders=rec.leaders(sp,(query,target,score))
    eligible=[]
    for x in range(len(sp)):
        a=label[x]
        if not single[a]:
            continue
        for i in range(leaders.offsets[x],leaders.offsets[x+1]):
            y=int(leaders.target[i])
            b=label[y]
            if x>=y or not single[b] or parent[sp[x]]==parent[sp[y]]:
                continue
            j=rec._find(sp,leaders,y,sp[x])
            if j<0 or leaders.target[j]!=x:
                continue
            margin=1.-max(leaders.runner_up[i]/leaders.score[i],leaders.runner_up[j]/leaders.score[j])
            if margin<.15 or min(lengths[x],lengths[y])<.75*max(lengths[x],lengths[y]):
                continue
            if len(groups[a])+len(groups[b])<3:
                continue
            eligible.append((-min(leaders.score[i],leaders.score[j]),int(a),int(b)))
    chosen={}
    occupied=set()
    for minus,a,b in sorted(eligible):
        if a in occupied or b in occupied:
            continue
        key=tuple(sorted((int(parent[sp[groups[a][0]]]),int(parent[sp[groups[b][0]]]))))
        chosen.setdefault(key,[]).append((a,b))
        occupied.update([a,b])
    return [row for block in chosen.values() if len(block)>=min_links for row in block[:30]]


def splits(path,species):
    import dendropy
    t=dendropy.Tree.get(path=str(path),schema="newick",preserve_underscores=True)
    raw=set(x.taxon.label for x in t.leaf_node_iter())
    if raw!=set(species):
        raise ValueError("Mismatched species tree")
    out=set()
    for node in t.internal_nodes():
        clade=frozenset(z.taxon.label for z in node.leaf_iter())
        if 2<=len(clade)<=len(raw)-2:
            out.add(frozenset([clade,frozenset(raw-clade)]))
    return out


def assess(r,dest):
    label=r["case"]
    source=REC/"results/R034c-dev"/label/"phy"
    path=source/"out"/WORKING
    names,species,*_=load_accuracy_checkpoint(path/"high_sensitivity_checkpoint")
    sp=np.array(species,np.int32)
    ids={g:i for i,g in enumerate(names)}
    files=sorted(p.name for p in (source/"input").iterdir())
    sequences,owners=pp._load_sequence_data(str(source/"input"),files)
    lengths=np.array([len(sequences[g]) for g in names])
    candidates=pp._read_clusters(path/"phylogeny_candidate_superfamilies.txt")
    groups=[[ids[g] for g in block] for block in candidates]
    ceiling=REC/"results/R087b-dev"
    name=label+".npz"
    if digest(ceiling/name)!=read(ceiling/"verified.json")["files"][name]:
        raise ValueError("Changed pilot")
    data=np.load(ceiling/name)
    pairs=links(sp,groups,data["x"],data["y"],data["scores"],lengths)
    record=dict(case=label,available=len(data["x"]),joins=len(pairs),markers=0,status="insufficient",
                true_splits=None,common=None,rf=None,tp=None,fp=None,fn=None,precision=None,recall=None,f1=None)
    if not pairs:
        return record
    orig=pp.select_species_tree_families
    def choose(records,gene_species,seq,expected):
        occupied={i for row in pairs for i in row}
        normal=[block for i,block in enumerate(records) if i not in occupied]
        extra=[(f"Placement{k:04d}",tuple(sorted(records[a][1]+records[b][1]))) for k,(a,b) in enumerate(pairs)]
        kept=orig(normal+extra,gene_species,seq,expected)
        return kept+[row for row in extra if row not in kept]
    out=dest/label/"out"
    (out/WORKING).mkdir(parents=True)
    shutil.copyfile(path/"phylogeny_candidate_superfamilies.txt",out/WORKING/"orthohmm_edges_clustered.txt")
    write(dest/label/"markers.json",pairs)
    pp.select_species_tree_families=choose
    config=pp.PhylogenyConfig(mode="reconcile",root_duplication_rule="species_overlap",
                     pair_orthology_rule="positive_paralogy",species_tree_rooting="min_variance")
    try:
        result=pp.run_phylogeny_stage(str(source/"input"),str(out),files,config,task_cpus(),
                        read(path/"phylogeny_candidate_merges.json"))
    finally:
        pp.select_species_tree_families=orig
    keys=native_pairs(out/PHY/"orthohmm_pairwise_orthologs.tsv",ids,sp)
    entry=next(z for z in sim.cases(ARCHIVE) if f"{z['condition']}_{z['seed']}"==label)
    _,truth,records,_,_=case_inputs(entry,"dev")
    if any(digest(source/"input"/Path(f["path"]).name)!=f["sha256"] for f in records):
        raise ValueError("Changed simulation input")
    positives=np.array(sorted(min(ids[a],ids[b])*len(ids)+max(ids[a],ids[b])
                              for a,b in truth["ortholog_pairs"]),np.int64)
    exp=splits(WORK/"publication_variable_simulation_panel_v2/native"/label/"T/ExtantTree.nwk",owners.values())
    got=splits(out/PHY/"species_tree.rooted.nwk",owners.values())
    record.update(markers=result.species_tree_families,status="inferred",true_splits=len(exp),
                  common=len(exp&got),rf=len(exp^got),**summary(keys,positives))
    return record


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("run")
    args=p.parse_args()
    dest=REC/f"results/{args.run}"
    dest.mkdir(parents=True)
    results=[]
    clock={}
    for r in rows(HERE/"R087b_ceiling.tsv"):
        with timed(clock,r["case"]):
            results.append(assess(r,dest))
            print(results[-1],flush=True)
    table(dest/"placement.tsv",results)
    write(dest/"verified.json",dict(job=os.environ["SLURM_JOB_ID"],dataset="dev",clock=clock,
          source=digest(__file__),files={p.name:digest(p) for p in dest.iterdir() if p.is_file()}))
