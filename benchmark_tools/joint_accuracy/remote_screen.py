"""J012. Cheap HMM screening between families, not orthology assignments."""
from dataclasses import dataclass
from itertools import product
from pathlib import Path

import numpy as np

from orthohmm.search import engine
from orthohmm.search.sequences import SpeciesSequences

from ancestry_scopes import compact,components,eligible,members
from witness_graph import LIMIT


SCREENS = {"k4":(4,False),"k3":(3,False),"r4":(4,True),"r5":(5,True)}
RECIPES = tuple(product((1,2),SCREENS,(8,24)))
PRIMARY = (2,"r4",8)
CUTOFF = .0001
MATRIX = "BLOSUM62"


def name(recipe):
    k,seed,cap = recipe
    return f"{k}_{seed}_{cap}"


def packed(ids,seqs):
    if not ids or len(ids)!=len(seqs) or len(set(ids))!=len(ids):
        raise ValueError("Invalid sequence collection")
    lengths = np.array([len(s) for s in seqs],np.int32)
    if np.any(lengths<=0):
        raise ValueError("Empty sequence")
    offsets = np.cumsum(lengths,dtype=np.int64)-lengths
    return SpeciesSequences("proteins",ids,np.concatenate(seqs),offsets,lengths)


def database(folder,names):
    sequences = {}
    for f in sorted(Path(folder).iterdir()):
        batch = SpeciesSequences.from_fasta(str(f),f.name)
        for i,g in enumerate(batch.ids):
            if g in sequences:
                raise ValueError("Duplicate gene")
            sequences[g] = batch.get_sequence(i)
    if sequences.keys()!=set(names):
        raise ValueError("Unexpected gene set")
    return packed(names,[sequences[g] for g in names])


def select(db,rows):
    return packed([db.ids[g] for g in rows],[db.get_sequence(g) for g in rows])


def representatives(db,h,labels):
    """Use only observed similarity and sequence content for prioritization."""
    main,alt = [],[]
    for block,row in enumerate(members(labels)):
        if not len(row) or len(row)>LIMIT:
            continue
        if len(row)==1:
            main.append(row[0])
            continue
        median = np.median(db.lengths[row])
        mask = (db.lengths[row]*4>=3*median)&(db.lengths[row]*3<=4*median)
        # An even, bimodal length distribution can have no near-median member.
        # Exclude such a block from remote search instead of choosing one tail.
        if not mask.any():
            continue
        rank,near,seq = {},{},{}
        for i in row[mask]:
            p = slice(h.start[i],h.start[i+1])
            target = h.target[p]
            use = (target!=i)&(labels[target]==block)
            neighbors = dict(zip(target[use],h.value[p][use]))
            near[i] = neighbors
            seq[i] = db.get_sequence(i).tobytes()
            rank[i] = (-len(neighbors),-float(sum(sorted(neighbors.values()))),
                    abs(db.lengths[i]-median),seq[i],int(i))
        first = min(rank,key=rank.get)
        main.append(first)
        other = [j for j in rank if seq[j]!=seq[first]]
        if other:
            def key(j):
                return (max(near[first].get(j,0.),near[j].get(first,0.)),rank[j])
            alt.append(min(other,key=key))
    return np.asarray(main,np.int32),np.asarray(alt,np.int32)


def neighbors(reps,db,labels,seed,cap,threads):
    k,reduced = SCREENS[seed]
    n = len(labels)
    if not len(reps):
        return np.empty(0,np.int64),np.empty(0,np.int64)
    subset = select(db,reps)
    ids,offset = engine.prefilter_candidates(subset,subset,k=k,use_reduced_alphabet=reduced,
            min_total_hits=2,min_diag_hits=1,diag_bin_width=10,max_candidates_per_query=cap,
            n_threads=threads,sub_matrix=engine.get_matrix(MATRIX),phase_a_topk=256)
    q = np.repeat(reps,np.diff(offset))
    pos = np.arange(len(ids))-np.repeat(offset[:-1],np.diff(offset))
    t = reps[ids]
    keep = labels[q]!=labels[t]
    a = np.minimum(q,t).astype(np.int64)
    b = np.maximum(q,t)
    return (a*n+b)[keep],pos[keep]


def screen(db,h,labels,threads=1,recipes=RECIPES):
    main,other = representatives(db,h,labels)
    codes,counts = {},{}
    for nr,seed in sorted({r[:2] for r in recipes}):
        reps = main if nr==1 else np.r_[main,other]
        caps = [c for k,s,c in recipes if (k,s)==(nr,seed)]
        keys,pos = neighbors(reps,db,labels,seed,max(caps),threads)
        for cap in caps:
            marker = name((nr,seed,cap))
            codes[marker] = np.unique(keys[pos<cap])
            counts[marker] = len(reps)
    return codes,counts


@dataclass
class Evidence:
    pairs: np.ndarray
    raw: np.ndarray
    scaled: np.ndarray
    significant: np.ndarray

    def subset(self,codes):
        indices = np.searchsorted(self.pairs,codes)
        if len(indices) and (indices.max()>=len(self.pairs) or not np.array_equal(self.pairs[indices],codes)):
            raise ValueError("Missing requested comparisons")
        return Evidence(codes,self.raw[indices],self.scaled[indices],self.significant[indices])


def score(db,sp,pairs,threads=1):
    """Score only requested cells. Preserve the original target library sizes."""
    n = len(sp)
    if (n!=len(db.ids) or sp.min()<0 or pairs.ndim!=1 or (np.diff(pairs)<=0).any() or
            (pairs<0).any() or (pairs>=n*n).any() or not engine.is_c_available()):
        raise ValueError("Invalid or non-native directed scoring")
    q,t = divmod(pairs,n)
    offset = np.r_[0,np.cumsum(np.bincount(q,minlength=n))]
    residues = np.zeros(sp.max()+1,np.int64)
    np.add.at(residues,sp,db.lengths)
    result = engine._score_candidates(db,db,t.astype(np.int32),offset,
               engine.get_matrix(MATRIX),engine.get_background_freqs(MATRIX),
               *engine.get_ka_params(MATRIX),64,threads,use_gpu=False,database_sizes=residues[sp])
    if not np.array_equal(q,result.query_indices) or not np.array_equal(t,result.target_indices):
        raise ValueError("Reordered query pairs")
    factor = np.sqrt(db.lengths[q].astype(float)*db.lengths[t])
    raw = np.rint(result.scores*factor).astype(np.int32)
    if not np.array_equal(raw/factor,result.scores):
        raise ValueError("Score roundtrip failure")
    return Evidence(pairs,raw,result.scores,result.evalues<CUTOFF)


def both_directions(indices,n):
    i,j = divmod(indices,n)
    if np.any(i>=j):
        raise ValueError("Expected canonical undirected pairs")
    return np.sort(np.r_[indices,j*n+i])


def nominate(evidence,codes,n):
    i,j = divmod(codes,n)
    one = evidence.subset(codes)
    two = evidence.subset(j*n+i)
    return codes[one.significant|two.significant]


def expand(labels,accepted,sp):
    n = len(sp)
    a,b = divmod(accepted,n)
    m = int(labels.max())+1
    connected = components(labels[a],labels[b],m)[labels]
    counts = np.bincount(connected)
    wide = compact(np.where(counts[connected]>LIMIT,m+labels,connected))
    return wide,eligible(members(wide),sp),int((counts>LIMIT).sum())
