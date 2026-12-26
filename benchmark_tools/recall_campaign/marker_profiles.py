"""R345. Independent bridges between stranded masked marker profiles."""
import os
from statistics import median
import sys

import numpy as np
import orthohmm.orthohmm
import leidenalg._c_leiden
import marker_span as parent
from common import REC,digest,write,read,task_cpus,timed
from partial_review import source
from panel import rows
from profile_trial import bank,verify
from report import table
from simulate_consensus import data,SpeciesSequences

pe = bank.pe


def masked(groups,sp):
    blocks,ids = [],[]
    for i,group in enumerate(groups):
        genes = np.asarray(group,np.int32)
        use = genes[np.bincount(sp[genes])[sp[genes]]==1]
        if len(use):
            blocks.append(use)
            ids.append(i)
    return blocks,ids


def library(db,sp,blocks):
    multi = [g for g in blocks if len(g)>1]
    built = pe.build_cluster_profiles(multi,db.ids,db,"BLOSUM62",1,gene_to_species=sp,
                 min_cluster_size=2,min_species_count=2,sequence_weighting=bank.WEIGHT)
    if not built or set(built)!=set(range(len(multi))):
        raise ValueError("Missing masked profiles")
    ids,packed = pe._pack_profiles(built)
    insert,transition = packed[-2:]
    matrix = np.zeros((256,20),np.int8)
    matrix[:20] = pe.get_matrix("BLOSUM62")
    positions = iter(ids)
    sequences,emissions = [],[]
    for part in blocks:
        if len(part)>1:
            profile = built[next(positions)]
            code = profile.consensus
            emission = profile.match_emissions
        else:
            i = part[0]
            code = db.flat_sequences[db.offsets[i]:db.offsets[i]+db.lengths[i]]
            emission = matrix[code]
        sequences.append(code)
        emissions.append(emission)
    lengths = np.array([len(x) for x in sequences],np.int32)
    offset = np.cumsum(lengths,dtype=np.int64)-lengths
    consensus = SpeciesSequences("marker",range(len(blocks)),np.concatenate(sequences).astype(np.uint8),
                                 offset,lengths)
    return consensus,(np.vstack(emissions).astype(np.int8),insert,transition,offset,lengths)


def leaders(db,packed,incidence,cpu):
    n = len(incidence)
    if not pe.is_c_available():
        raise RuntimeError("Frozen native kernel required")
    nearest = np.full(n,-1,np.int32)
    score = np.zeros(n,np.int32)
    gaps = np.zeros(n,float)
    lengths = db.lengths.astype(float)
    total = 0
    for start in range(0,n,64):
        block = incidence[start:start+64]
        valid = (block@incidence.T)==0
        x,y = np.nonzero(valid)
        if not len(x):
            continue
        keys = np.column_stack((x+start,y)).astype(np.int32)
        raw = pe._score_profile_pairs(*packed,db,keys,64,cpu)
        total += len(raw)
        table = np.zeros(valid.shape,np.int32)
        table[x,y] = raw
        values = table/np.sqrt(lengths[start:start+64,None]*lengths[None,:])
        i = np.arange(len(block))
        j = np.argmax(values,axis=1)
        top = values[i,j]
        values[i,j] = 0
        useful = top>0
        ix = start+i[useful]
        nearest[ix] = j[useful]
        score[ix] = table[i[useful],j[useful]]
        gaps[ix] = 1-values.max(axis=1)[useful]/top[useful]
    if total%2 or np.any(nearest==np.arange(n)):
        raise ValueError("Invalid disjoint scoring")
    lam,k = pe.get_ka_params("BLOSUM62")
    e = k*lengths*lengths.sum()*np.exp(-lam*score.astype(float))
    return dict(nearest=nearest,score=score,gap=gaps,e=e,length=db.lengths),total


def propose(state):
    y,gap,e,length = (state[k] for k in ("nearest","gap","e","length"))
    valid = (y>=0)&(gap>=.15)&(e<1e-4)
    hits = []
    for x in np.flatnonzero(valid):
        t = y[x]
        if (x<t and valid[t] and y[t]==x and
                2*min(length[x],length[t])>=max(length[x],length[t])):
            hits.append((int(x),int(t)))
    return hits


def formation(blocks,sp,lengths,matching):
    direct = dict(matching)
    consumed = {i for pair in matching for i in pair}
    if len(consumed)!=2*len(matching):
        raise ValueError("Multiple joins")
    ranked = []
    for i,genes in enumerate(blocks):
        if i in direct:
            genes = np.r_[genes,blocks[direct[i]]]
        elif i in consumed:
            continue
        if len(np.unique(sp[genes]))!=len(genes):
            raise ValueError("Taxon duplication")
        if len(genes)>1:
            ranked.append((-len(genes),-float(median(lengths[genes])),i,genes))
    ordered = sorted(ranked)
    n = len(np.unique(sp))
    spans = [sp[v[-1]] for v in ordered]
    take,reserved,connected = parent.cover(spans,n)
    selected = [ordered[i] for i in take]
    used = [int(r[2]) for r in selected if r[2] in direct]
    selected_cut = parent.mincut(n,[sp[v[-1]] for v in selected])
    all_cut = parent.mincut(n,spans)
    if selected_cut>all_cut or connected>selected_cut:
        raise ValueError("Invalid cut")
    return selected,used,dict(sources=len(blocks),joins=len(matching),reserved=reserved,
               selected=len(selected),used=len(used),all_cut=all_cut,cuts=selected_cut,advance=selected_cut>=3)


def case(row,dest,cpu,clock):
    stage,key = row["stage"],row["case"]
    root,status = parent.parent.locate(stage,key)
    _,seqs,_,_,_,names,sp,groups,sha = parent.parent.load(root)
    if sha!=row["source"] or row["advance"]!="False" or status["status"]=="complete":
        raise ValueError("Wrong exposed case")
    db = data(names,root)
    blocks,ids = masked(groups,sp)
    if not np.array_equal(db.lengths,[len(seqs[k]) for k in names]):
        raise ValueError("Sequence order changed")
    control,_,old = formation(blocks,sp,db.lengths,[])
    original = REC/"results/R342-exposed"/(key+".json")
    if ([[names[g] for g in v[-1]] for v in control]!=read(original) or
        old["all_cut"]!=int(row["all_cut"]) or old["cuts"]!=int(row["after"])):
        raise ValueError("R342 control")
    with timed(clock,key+"_build"):
        markers,packed = library(db,sp,blocks)
    with timed(clock,key+"_score"):
        present = np.zeros((len(blocks),len(np.unique(sp))),bool)
        for i,genes in enumerate(blocks):
            present[i,sp[genes]] = True
        state,total = leaders(markers,packed,present,cpu)
        matches = propose(state)
    selected,used,stats = formation(blocks,sp,db.lengths,matches)
    output = [{"origin":[ids[x],ids[dict(matches)[x]]] if x in used else [ids[x]],
               "genes":[names[v] for v in genes]} for _,_,x,genes in selected]
    write(dest/(key+".json"),output)
    np.savez_compressed(dest/(key+".npz"),ids=np.array(ids),**state)
    return dict(stage=stage,case=key,condition=row["condition"],seed=row["seed"],
                taxa=row["taxa"],source=sha,old_cut=old["cuts"],scored=total,**stats)


def run(dest):
    build = verify()
    ref = REC/"results/R342-exposed"
    if source(ref)["method"]!=digest(parent.__file__):
        raise ValueError("Parent changed")
    dest.mkdir()
    cpu,clock = task_cpus(),{}
    results = [case(row,dest,cpu,clock) for row in rows(ref/"coverage.tsv")]
    if len(results)!=23 or build!=verify():
        raise ValueError("Input set drift")
    table(dest/"coverage.tsv",results)
    write(dest/"verified.json",dict(dataset="exposed",job=os.environ["SLURM_JOB_ID"],clock=clock,
        method=digest(__file__),parent=digest(ref/"verified.json"),build=build,
        files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1])
