"""R845. Preserve pair identities while changing SIMD grouping and profile order."""
import faulthandler
import os
import shutil
import sys
from unittest.mock import patch

import numpy as np

import stock_parity as parity
from common import REC,digest,task_cpus,write
from report import table
from validation_register import records
from orthohmm.search import engine,missing_taxa as mt,secondary
from orthohmm.search.sequences import SpeciesSequences


def layouts(tag,rows,taxa):
    a,b = np.arange(rows),np.array(taxa)
    if tag=="reverse":
        return a[::-1],b[::-1],17
    if tag=="packed":
        rng = np.random.default_rng(61845)
        return rng.permutation(a),rng.permutation(b),len(b)
    raise ValueError("Unknown layout")


def material(model,order):
    ids = model["ids"]
    lookup = np.empty(len(ids),np.int32)
    lookup[ids] = np.arange(len(ids))
    db = SpeciesSequences("targets",range(len(ids)),model["flat"],
                          model["offset"][ids],model["lengths"][ids])
    query = model["genes"][order]
    lengths = model["lengths"][query]
    flat = secondary._gather(model["flat"],model["offset"][query],lengths)
    q = SpeciesSequences("queries",range(len(query)),flat,
                         np.cumsum(lengths,dtype=np.int64)-lengths,lengths)
    return q,db,lookup


def compare(pending,reference,ids,result,raw):
    r,c = np.nonzero(pending>=0)
    choice,normalized,evalues = (z[r,c] for z in reference)
    if (not np.array_equal(result.query_indices,r)
            or not np.array_equal(result.target_indices,pending[r,c])
            or not np.array_equal(choice,ids[result.target_indices])
            or result.candidate_count!=len(raw) or len(raw)!=len(choice)
            or normalized.shape!=result.scores.shape or evalues.shape!=result.evalues.shape
            or raw.dtype!=np.int32 or np.any(~np.isfinite(result.evalues))
            or np.any(~np.isfinite(result.scores))):
        raise ValueError("Batch changed comparison identities")
    scored,e = result.scores,result.evalues
    bad = (normalized!=scored)|(evalues!=e)
    return dict(tested=len(r),significant=int((e<1.e-4).sum()),
                norm_diff=int((normalized!=scored).sum()),eval_diff=int((evalues!=e).sum()),
                lost=int(((evalues<1.e-4)&(e>=1.e-4)).sum()),
                gained=int(((evalues>=1.e-4)&(e<1.e-4)).sum())),r,c,bad


def process(model,tag,dest,threads):
    order,taxa,width = layouts(tag,len(model["genes"]),model["taxa"])
    q,db,lookup = material(model,order)
    native = engine.batch_viterbi_multipair_c
    results = []
    chunks = []
    def observe(*args,**kwargs):
        if kwargs.get("n_threads")!=threads:
            raise ValueError("CPU count")
        val = native(*args,**kwargs)
        chunks.append(val)
        return val
    for i in range(0,len(taxa),width):
        cols = taxa[i:i+width]
        view = tuple(model[k][np.ix_(order,cols)] for k in ("choice","norm","values"))
        chosen = view[0]
        pending = np.where(chosen<0,-1,lookup[chosen]).astype(np.int32)
        chunks.clear()
        with patch.object(engine,"batch_viterbi_multipair_c",observe), \
             patch.object(engine,"batch_viterbi_c",side_effect=ValueError("Scalar fallback")), \
             patch.object(engine,"batch_viterbi_score",side_effect=ValueError("JIT fallback")):
            result = mt._score(q,db,"BLOSUM62",threads,model["sizes"][model["ids"]],pending)
        raw = np.concatenate(chunks)
        record,r,c,bad = compare(pending,view,model["ids"],result,raw)
        # The integer reference is unambiguous; additionally require its
        # division to reproduce every stored normalized score exactly.
        norm = view[1][r,c]
        scale = np.sqrt(q.lengths[r].astype(float)*db.lengths[pending[r,c]])
        original = np.rint(norm*scale).astype(np.int32)
        if not np.array_equal(original/scale,norm):
            raise ValueError("Noninvertible reference")
        bad |= raw!=original
        if bad.any():
            np.savez(dest/f"mismatch-{i}.npz",row=order[r[bad]],col=cols[c[bad]],old=original[bad],
                     new=raw[bad],norm=result.scores[bad],evalues=result.evalues[bad])
        data = dict(block=i//width,width=len(cols),chunks=len(chunks),**record,
                    raw_diff=int((raw!=original).sum()),raw=parity.sha(raw),
                    query_order=parity.sha(order),taxon_order=parity.sha(cols))
        results.append(data)
        table(dest/"layout.tsv",results)
        print(i,{k:v for k,v in data.items() if type(v) is int},flush=True)
    return results


def run(label):
    faulthandler.enable()
    tag = label.split("-")[1]
    if task_cpus()!=4 or shutil.disk_usage(REC).free<220*2**30 or not engine.is_c_available():
        raise ValueError("Resource or kernel check failed")
    dest = REC/"results"/label
    dest.mkdir()
    d = parity.design.Dataset("qfo")
    model = parity.canonical(d)
    check, = records("R810_parity")
    results = process(model,tag,dest,4)
    if (sum(r["tested"] for r in results)!=int(check["proposals"]) or
            sum(r["width"] for r in results)!=int(check["targets"])):
        raise ValueError("Missing comparisons")
    write(dest/"verified.json",dict(dataset=tag,job=os.environ["SLURM_JOB_ID"],script=digest(__file__),
          anchor=model["native"],matrix=model["primary"],reader=digest(parity.__file__),
          files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1])
