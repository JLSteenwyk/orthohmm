"""R770. Compare each positive supplementary hit to unbatched int32 arithmetic."""
import faulthandler
from hashlib import sha256
import os
import sys

import numpy as np

from common import REC,digest,read,timed,write,task_cpus
from report import table
import recovery_replay as rr
from overlap_probe import identify
from orthohmm.search import engine,viterbi
from orthohmm.search.sequences import SpeciesSequences


def score(db,query,target,matrix,threads,chunk=2048):
    """Change packing and grouping; do not use the supplementary search or its gatherer."""
    profiles,index = np.unique(query,return_inverse=True)
    index = index.ravel().astype(np.int32)
    order = np.argsort(index,kind="stable")
    rows = index[order]
    offsets = np.searchsorted(rows,np.arange(0,len(profiles),chunk))
    scalar,simd = np.empty(len(index),np.int32),np.empty(len(index),np.int32)
    for first,start in enumerate(offsets):
        low = first*chunk
        which = profiles[low:low+chunk]
        genes = db.lengths[which]
        flat = np.concatenate([db.flat_sequences[o:o+n] for o,n in zip(db.offsets[which],genes)])
        part = SpeciesSequences("selected",range(len(which)),flat,
                     np.cumsum(genes,dtype=np.int64)-genes,genes)
        emissions = engine.build_profiles_batch(part,engine.get_matrix(matrix),
                                                 engine.get_background_freqs(matrix))
        ix = order[start:offsets[first+1] if first+1<len(offsets) else None]
        pairs = np.column_stack((index[ix]-low,target[ix])).astype(np.int32)
        args = (*emissions,db.flat_sequences,db.offsets,db.lengths,pairs,64)
        scalar[ix] = viterbi.batch_viterbi_c(*args,n_threads=threads,xdrop=0,use_avx2=False)
        simd[ix] = viterbi.batch_viterbi_multipair_c(*args,n_threads=threads)
        if first%10==0:
            print("block",first,"of",len(offsets),"hits",len(ix),flush=True)
    return scalar,simd


def analyze(db,query,target,raw,batched,original):
    denom = np.sqrt(db.lengths[query].astype(np.float64)*db.lengths[target])
    if not np.all(denom>0) or not np.isfinite(original).all():
        raise ValueError("Expected positive lengths and finite normalized scores")
    normalized = raw/denom
    different = np.flatnonzero((normalized!=original)|(raw!=batched))
    examples = [[int(query[i]),int(target[i]),int(raw[i]),int(batched[i]),
                 float(normalized[i]),float(original[i])] for i in different[:10]]
    return dict(n=len(query),unique_profiles=len(np.unique(query)),max_raw=int(raw.max()),
                above_int16=int((raw>32767).sum()),raw_digest=sha256(raw).hexdigest(),
                scalar_vs_regrouped=int((raw!=batched).sum()),
                scalar_vs_original=int((normalized!=original).sum()),
                regrouped_vs_original=int((batched/denom!=original).sum()),
                examples=examples)


def run(name,parent):
    faulthandler.enable()
    dest = REC/"results"/name
    dest.mkdir()
    clock = {}
    with timed(clock,"inputs"):
        previous = REC/"results"/parent
        verified = previous/"verified.json"
        record = read(verified)
        if any(digest(previous/k)!=v for k,v in record["files"].items()):
            raise ValueError("Unverified diagnostic")
        rr.check()
        names,sp,*_ = rr.load_accuracy_checkpoint(rr.CHECK)
        files = str(rr.ORIGINAL/"input")
        store = rr.SequenceStore.from_fasta_directory(files,list(rr.app.fetch_fasta_files(files)))
        _,ids,db,_sizes = rr.missing_taxa._database(store,dict(zip(names,range(len(names)))),sp)
        q,t,s = [np.load(previous/(a+".npy"),allow_pickle=False) for a in ("q","t","s")]
        sig = identify((q,t,s))
        expected = read(rr.PRIOR/"metrics.json")
        if (sig!=read(previous/"overlap.json")["supplement"] or
                len(q)!=expected["counts"]["recovery_significant_hits"]):
            raise ValueError("Different search")
        row = np.argsort(ids).astype(np.int32)
        a,b = row[q],row[t]
    with timed(clock,"score"):
        raw,batched = score(db,a,b,expected["metadata"]["substitution_matrix"],task_cpus())
    result = analyze(db,a,b,raw,batched,s)
    result.update(source=digest(verified),supplement=sig)
    print(result,flush=True)
    table(dest/"scores.tsv",[result])
    if result["examples"]:
        np.savez(dest/"discordance.npz",raw=raw,regrouped=batched)
        raise ValueError("Different HMM scores")
    write(dest/"verified.json",dict(dataset=name.split("-")[1],job=os.environ["SLURM_JOB_ID"],
          script=digest(__file__),clock=clock,files={"scores.tsv":digest(dest/"scores.tsv")}))


if __name__=="__main__":
    run(*sys.argv[1:])
