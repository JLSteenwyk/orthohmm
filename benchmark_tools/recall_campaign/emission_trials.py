"""R854. Exact one-pass emission lookup; no change to residue alphabet or scores."""
import os
import sys
import time

import numpy as np

from common import REC, digest, task_cpus, write
from report import table
import score_repeat as repeat
import secondary_layout as layout

ALPHABET = 20
KINDS = ("stock","sentinel","lookup")


def emission(flat,matrix,kind):
    if flat.dtype!=np.uint8 or matrix.shape!=(ALPHABET,ALPHABET) or matrix.dtype!=np.int8:
        raise ValueError("Wrong emission types")
    if kind=="sentinel":
        grid = np.empty((ALPHABET+1,ALPHABET),np.int8)
        grid[:ALPHABET] = matrix
        grid[ALPHABET] = 0
        return np.take(grid,flat,axis=0,mode="clip")
    if kind=="lookup":
        grid = np.zeros((256,ALPHABET),np.int8)
        grid[:ALPHABET] = matrix
        return grid[flat]
    raise ValueError("No such lookup")


def sequence(query,a,b):
    begin,end = query.offsets[a],query.offsets[b-1]+query.lengths[b-1]
    return layout.SpeciesSequences(query.species_file,query.ids[a:b],query.flat_sequences[begin:end],
                                   query.offsets[a:b]-begin,query.lengths[a:b])


def rotate(i):
    return KINDS[i:]+KINDS[:i]


def run(label):
    if task_cpus()!=1:
        raise ValueError("Expected 1 CPU")
    dest = REC/"results"/label
    dest.mkdir()
    engine = layout.engine
    matrix = engine.get_matrix("BLOSUM62")
    bg = engine.get_background_freqs("BLOSUM62")
    model = layout.parity.canonical(layout.parity.design.Dataset("qfo"))
    query,db,sizes,arrays = repeat.inputs(model)
    sums = repeat.sums(arrays)
    c = np.count_nonzero(arrays["pending"]>=0,axis=1)
    chunks = list(engine._query_blocks(query,np.r_[0,np.cumsum(c)],False))
    if len(chunks)!=52 or chunks[0][0]!=0 or chunks[-1][-1]!=query.num_sequences:
        raise ValueError("Wrong reference")
    stats = []
    sha = layout.parity.sha
    for k,(a,b) in enumerate(chunks):
        q = sequence(query,a,b)
        flat = q.flat_sequences
        n_unknown = int(np.count_nonzero(flat>=ALPHABET))
        ref = sha(emission(flat,matrix,"lookup"))
        for run_index in range(3):
            for kind in rotate((k+run_index)%3):
                print(k,run_index,kind,flush=True)
                start = time.perf_counter()
                cpu = time.process_time()
                if kind=="stock":
                    out = engine.build_profiles_batch(q,matrix,bg)[0]
                else:
                    out = emission(flat,matrix,kind)
                elapsed = time.perf_counter()-start
                computation = time.process_time()-cpu
                if (out.shape!=(len(flat),ALPHABET) or out.dtype!=np.int8
                        or not out.flags.c_contiguous or sha(out)!=ref):
                    raise ValueError("Different emission profile")
                del out
                stats.append(dict(chunk=k,rep=run_index,method=kind,sequences=b-a,
                                  residues=len(flat),unknown=n_unknown,wall=elapsed,cpu=computation,
                                  reference=ref))
        diff = repeat.disagreement(sums,repeat.sums(arrays))
        if diff:
            write(dest/"event.json",dict(chunk=k,diff=diff))
            raise ValueError("Stored reference changed")
        table(dest/"profiles.tsv",stats)
    write(dest/"verified.json",dict(dataset="qfo",job=os.environ["SLURM_JOB_ID"],script=digest(__file__),
          reader=digest(repeat.__file__),numpy=np.__version__,anchor=model["native"],
          files={"profiles.tsv":digest(dest/"profiles.tsv")}))


if __name__=="__main__":
    run(sys.argv[1])
