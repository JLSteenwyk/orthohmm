"""R855 paired full-profile microcheck; R856 live replay. Research only."""
import os
import sys
import time
from unittest.mock import patch

import numpy as np

from common import REC,digest,task_cpus,write
import emission_trials as trial
from report import table
from validation_register import records


def proposed(species_seqs,sub_matrix,bg_freqs,gap_open=-12,gap_extend=-3):
    flat = trial.emission(species_seqs.flat_sequences,sub_matrix,"sentinel")
    gap_close = max(gap_extend+1,-1)
    transitions = np.array([0,gap_open,gap_open,gap_close,gap_extend,gap_close,gap_extend],
                           dtype=np.int32)
    return flat,np.full(20,-1,np.int8),transitions,species_seqs.offsets.copy(),species_seqs.lengths.copy()


def fingerprints(data):
    return tuple((a.dtype.str,a.shape,trial.layout.parity.sha(a)) for a in data)


def compare(q,matrix,bg,expected,k,first,second):
    for i in range(6):
        hashes = []
        rows = []
        for ix in ((k+i)%2,1-(k+i)%2):
            method = (first,second)[ix]
            start = time.perf_counter()
            cpu = time.process_time()
            out = method(q,matrix,bg)
            cost = time.process_time()-cpu
            wall = time.perf_counter()-start
            if len(out)!=5 or not all(a.flags.c_contiguous for a in out):
                raise ValueError("Unexpected layout")
            hashes.append(fingerprints(out))
            del out
            rows.append(dict(chunk=k,rep=i,slot=len(rows),method=("stock","sentinel")[ix],
                             seconds=wall,cpu=cost,reference=expected))
        if hashes[0]!=hashes[1] or hashes[0][0][-1]!=expected:
            raise ValueError("Paired full profile did not match")
        yield from rows


def run(label):
    if task_cpus()!=1:
        raise ValueError("Expected 1 CPU")
    engine = trial.layout.engine
    dest = REC/"results"/label
    dest.mkdir()
    model = trial.layout.parity.canonical(trial.layout.parity.design.Dataset("qfo"))
    q,db,sizes,arrays = trial.repeat.inputs(model)
    c = np.count_nonzero(arrays["pending"]>=0,axis=1)
    chunks = list(engine._query_blocks(q,np.r_[0,np.cumsum(c)],False))
    refs = records("R854_profiles",method="stock",rep="0")
    if len(chunks)!=len(refs) or len(chunks)!=52:
        raise ValueError("Different query blocks")
    matrix = engine.get_matrix("BLOSUM62")
    bg = engine.get_background_freqs("BLOSUM62")
    sums = trial.repeat.sums(arrays)
    recs = []
    for k,((a,b),ref) in enumerate(zip(chunks,refs,strict=True)):
        sample = trial.sequence(q,a,b)
        if k!=int(ref["chunk"]) or b-a!=int(ref["sequences"]) or len(sample.flat_sequences)!=int(ref["residues"]):
            raise ValueError("Wrong input profile")
        print(k,flush=True)
        recs.extend(compare(sample,matrix,bg,ref["reference"],k,engine.build_profiles_batch,proposed))
        if sums!=trial.repeat.sums(arrays):
            raise ValueError("Changed reference")
        table(dest/"paired.tsv",recs)
    write(dest/"verified.json",dict(dataset="qfo",job=os.environ["SLURM_JOB_ID"],script=digest(__file__),
          reader=digest(trial.__file__),numpy=np.__version__,anchor=model["native"],
          files={"paired.tsv":digest(dest/"paired.tsv")}))


def live(label):
    name = label.split("-")[1]
    engine = trial.layout.engine
    original = trial.repeat.write
    def receipt(path,data):
        if path.name in ("verified.json","start.json"):
            data.update(experiment=digest(__file__),helper=digest(trial.__file__),builder="sentinel")
        original(path,data)
    with patch.object(engine,"build_profiles_batch",proposed),patch.object(trial.repeat,"write",receipt):
        trial.repeat.run(label)


if __name__=="__main__":
    (run if sys.argv[1].endswith("-qfo") else live)(sys.argv[1])
