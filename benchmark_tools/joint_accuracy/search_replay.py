"""J011. Diagnose search misses with exact native CPU scoring on small D panels only."""
import argparse
import numpy as np

import joint_runs as jr
from common import WORKING,digest,read,task_cpus,timed
from joint_evidence import base,code,finish,sources,verify
from report import table
from witness_extract import VIEWS,observed_inputs
from joint_scores import tab

from orthohmm.search import engine
from orthohmm.search.sequences import SpeciesSequences


MATRIX = "BLOSUM62"
THRESHOLDS = (1e-4,1e-2,1.)
MAX_GENES = 6500


def load(folder):
    return [SpeciesSequences.from_fasta(str(f),f.name) for f in sorted(folder.iterdir())]


def pack(species):
    ids = [name for s in species for name in s.ids]
    if len(ids)>MAX_GENES or not ids or len(ids)!=len(set(ids)):
        raise ValueError("Not a small simulation")
    lengths = np.concatenate([s.lengths for s in species])
    offsets = lengths.cumsum(dtype=np.int64)-lengths
    raw = np.concatenate([s.flat_sequences for s in species])
    if np.any(lengths<1) or int(lengths.sum())!=len(raw):
        raise ValueError("Invalid concatenation")
    return SpeciesSequences("combined",ids,raw,offsets,lengths)


def subset(db,lo,hi):
    start = db.offsets[lo]
    stop = db.offsets[hi-1]+db.lengths[hi-1]
    return SpeciesSequences(db.species_file,db.ids[lo:hi],db.flat_sequences[start:stop],
                            db.offsets[lo:hi]-start,db.lengths[lo:hi])


def exhaustive(db,threads,batch=80):
    if not engine.is_c_available():
        raise ValueError("Expected the frozen native scoring kernel")
    n = db.num_sequences
    if not 0<n<=MAX_GENES:
        raise ValueError("Not a small simulation")
    out = np.empty((n,n),np.int32)
    sub,bg = engine.get_matrix(MATRIX),engine.get_background_freqs(MATRIX)
    for lo in range(0,n,batch):
        hi = min(n,lo+batch)
        pairs = np.column_stack((np.repeat(np.arange(hi-lo,dtype=np.int32),n),
                                 np.tile(np.arange(n,dtype=np.int32),hi-lo)))
        scores = engine._score_block(subset(db,lo,hi),db,pairs,sub,bg,64,threads,False)
        out[lo:hi] = scores.reshape(hi-lo,n)
        if lo%(batch*8)==0:
            print("rows",hi,"of",n,flush=True)
    return out


def match(current,db):
    index = {g:i for i,g in enumerate(db.ids)}
    forward = np.asarray([index[g] for g in current.ids])
    if any(not np.array_equal(current.get_sequence(i),db.get_sequence(j))
           for i,j in enumerate(forward)):
        raise ValueError("Different amino acids in observation")
    return forward


def nominate(items,threads):
    start = np.r_[0,np.cumsum([len(s.ids) for s in items])]
    matrix = np.zeros((start[-1],start[-1]),np.bool_)
    sub = engine.get_matrix(MATRIX)
    for j,target in enumerate(items):
        index = engine.prepare_kmer_index(target,k=4,use_reduced_alphabet=False,target_only=True)
        for i,query in enumerate(items):
            t,off = engine.prefilter_candidates(query,target,k=4,use_reduced_alphabet=False,
                min_total_hits=4,min_diag_hits=1,diag_bin_width=10,max_candidates_per_query=100,
                n_threads=threads,sub_matrix=sub,prepared_index=index,phase_a_topk=5000)
            q = np.repeat(np.arange(len(query.ids)),np.diff(off))
            matrix[q+start[i],t+start[j]] = True
    return matrix


def calibrate(raw,current,items):
    lam,k = engine.get_ka_params(MATRIX)
    n = len(current.ids)
    sig = np.empty_like(raw,np.uint8)
    j = 0
    for target in items:
        f = j+target.num_sequences
        scores = raw[:,j:f].ravel()
        lens = np.repeat(current.lengths,f-j)
        e = engine.batch_estimate_evalues(scores,lens,int(target.lengths.sum()),lam,k)
        # 0 not retained through 3 most stringent. All inequalities strict.
        sig[:,j:f] = sum((e<bound).astype(np.uint8) for bound in THRESHOLDS).reshape(n,f-j)
        j = f
    if j!=n:
        raise ValueError("Wrong target library")
    return sig


def audit(folder,current,raw,candidate,levels):
    metric = read(folder/"metrics.json")
    expected = dict(accuracy_profile="high_sensitivity",substitution_matrix=MATRIX,
           evalue_threshold=THRESHOLDS[0],search_kmer_k=4,search_max_candidates_per_query=100,
           search_candidate_policy="single",search_min_total_hits=4)
    if any(metric["metadata"][k]!=v for k,v in expected.items()):
        raise ValueError("Incorrect search settings")
    cp = folder/"out"/WORKING/"high_sensitivity_checkpoint"
    names = (cp/"gene_names.txt").read_text().splitlines()
    lookup = {g:i for i,g in enumerate(current.ids)}
    order = np.array([lookup[g] for g in names])
    if sorted(order)!=list(range(len(current.ids))):
        raise ValueError("Wrong gene set")
    retained = candidate&(levels==len(THRESHOLDS))
    q,t,s = (np.load(cp/("hit_"+k+".npy"),allow_pickle=False)
             for k in ("queries","targets","scores"))
    i,j = order[q],order[t]
    if (len(i)!=int(retained.sum()) or not retained[i,j].all() or
            len(np.unique(i*len(order)+j))!=len(i)):
        raise ValueError("Directed hit identities do not reproduce")
    scaled = raw[i,j]/np.sqrt(current.lengths[i].astype(float)*current.lengths[j])
    if not np.array_equal(s,scaled):
        raise ValueError("Directed HMM scores do not reproduce")
    stats = dict(genes=len(order),combinations=len(order)**2,search_candidates=int(candidate.sum()),
                 significant_hits=len(i),exhaustive_hits=int((levels==len(THRESHOLDS)).sum()))
    for key in ("search_candidates","significant_hits"):
        if stats[key]!=metric["counts"][key]:
            raise ValueError("Inconsistent search total")
    return order,stats


def driver():
    return code(__file__,engine,jr)


def run(dest,key):
    if key not in {f"D{i}" for i in range(8)} or task_cpus()!=2:
        raise ValueError("Expected two physical cores on a development history")
    cpus = jr.cli.sim.pin_cores(2)
    jr.identities()
    root = base()/("J002-"+key)
    previous = base()/("J004-"+key)
    products = verify(previous)
    source = sources([root,previous])
    seal = verify(root)
    if seal["spec"]["key"]!=key or products["source"]!=sources([root]):
        raise ValueError("Different history")
    for view in VIEWS:
        folder = root/f"{view}-seq-R138"
        if products["observed"][f"{view}-seq"]!=observed_inputs(folder,"seq"):
            raise ValueError("Changed input or checkpoint")
    before,clock,stats = driver(),{},[]
    dest.mkdir()
    with timed(clock,"all_directed_scores"):
        db = pack(load(root/"intact-seq-R138/input"))
        raw = exhaustive(db,2)
        np.save(dest/"raw.npy",raw,allow_pickle=False)
    for view in VIEWS:
        with timed(clock,view):
            folder = root/f"{view}-seq-R138"
            row, = [r for r in tab(root/f"{view}.tsv") if r["arm"]=="R138" and r["mode"]=="seq"]
            check = read(folder/"audit.json")
            if (row["audit"]!=digest(folder/"audit.json") or
                    check["metrics"]!=digest(folder/"metrics.json")):
                raise ValueError("Invalid native receipt")
            items = load(folder/"input")
            current = pack(items)
            positions = match(current,db)
            scores = raw[np.ix_(positions,positions)]
            candidates = nominate(items,2)
            levels = calibrate(scores,current,items)
            order,summary = audit(folder,current,scores,candidates,levels)
            stats.append(dict(key=key,view=view,**summary))
            print(view,summary,flush=True)
            block = np.ix_(order,order)
            np.savez_compressed(dest/f"{view}.npz",candidate=candidates[block],
                                significance=levels[block],index=positions[order])
    if driver()!=before or source!=sources([root,previous]):
        raise ValueError("Source drift")
    jr.identities()
    table(dest/"counts.tsv",stats)
    finish(dest,clock,source,before,key=key,cpus=cpus,thresholds=THRESHOLDS,build=seal["recovery"])


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output")
    parser.add_argument("key")
    args = parser.parse_args()
    run(base()/args.output,args.key)
