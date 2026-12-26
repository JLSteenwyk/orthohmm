"""R100. Replace the full positional index with exact rolling, capped postings."""
import argparse
import numpy as np
from numba import njit
from orthohmm.search import prefilter
from check_missing import run
from common import REC,digest,write


@njit(cache=True)
def _limited_index(flat, offsets, lengths):
    """Order by gene then position, omitting overrepresented words entirely."""
    counts = np.zeros(531441, np.uint8)
    for i in range(len(lengths)):
        code = span = 0
        for j in range(lengths[i]):
            aa = flat[offsets[i] + j]
            if aa > 8:
                code = span = 0
                continue
            code = (code % 59049) * 9 + int(aa)
            span += 1
            if span >= 6 and counts[code] <= 32:
                counts[code] += 1
    starts = np.zeros(len(counts) + 1, np.int64)
    for k in range(len(counts)):
        starts[k + 1] = starts[k] + (counts[k] if counts[k] <= 32 else 0)
    records = np.empty(starts[-1], np.int64)
    cursor = starts[:-1].copy()
    for i in range(len(lengths)):
        code = span = 0
        for j in range(lengths[i]):
            aa = flat[offsets[i] + j]
            if aa > 8:
                code = span = 0
                continue
            code = (code % 59049) * 9 + int(aa)
            span += 1
            if span >= 6 and counts[code] <= 32:
                records[cursor[code]] = (i << 32) | (j - 5)
                cursor[code] += 1
    return starts, records


def index(t,k,use_reduced_alphabet):
    if k!=6 or not use_reduced_alphabet:
        raise ValueError("Wrong word")
    flat=prefilter._remap_flat(t.flat_sequences,prefilter.REDUCED_ALPHA,len(t.flat_sequences))
    offsets,entries=_limited_index(flat,t.offsets,t.lengths)
    return prefilter.PreparedKmerIndex(6,True,9,flat,offsets,entries,np.empty(0,np.int32),32)


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("dataset")
    p.add_argument("run")
    args=p.parse_args()
    dest=REC/f"results/{args.run}"
    dest.mkdir(parents=True)
    prefilter.prepare_kmer_index=index
    write(dest/"pilot.json",dict(script=digest(__file__)))
    run(args.dataset,dest,{},False)
