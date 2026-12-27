"""R582. Paired spot check and projected cost of an exact global second search.

The probe otherwise uses R008's own code, postings, full DB size and HMM.
Report process CPU, not expected speedups. One sampled target per size bin.
"""
import os
import sys
from time import process_time

import numpy as np

from common import HERE, REC, WORKING, digest, frozen, read, task_cpus, timed, verify, write
from panel import rows
from report import table
import rescue_search as search


def targets(sizes):
    if len(sizes) < 10 or min(sizes) < 1:
        raise ValueError("Need at least ten nonempty targets")
    for k, b in enumerate(np.array_split(np.argsort(sizes, kind="stable"), 10)):
        yield k, int(b[len(b)//2]), len(b)


def sample(full):
    q = np.arange(0, len(full.ids), 32)
    seq = [full.flat_sequences[full.offsets[i]:full.offsets[i]+full.lengths[i]] for i in q]
    lens = full.lengths[q]
    return search.SpeciesSequences("sample", [full.ids[i] for i in q], np.concatenate(seq),
            np.cumsum(lens, dtype=np.int64)-lens, lens)


def compare(block, chosen, result):
    keep = (block["rank"] == 1) & chosen[block["x"]]
    for k in ("x", "y", "rank", "score", "support"):
        if not np.array_equal(block[k][keep], result[k]):
            raise ValueError("R008 rank-one mismatch in " + k)
    return int(keep.sum())


def projections(count, scale, indexing, ranking, scoring):
    return dict(estimated_index=count*indexing, estimated_rank=count*ranking*scale,
                estimated_hmm=count*scoring*scale,
                estimated_cpu=count*(indexing+scale*(ranking+scoring)))


def probe(name, dest):
    dest.mkdir()
    clock = {}
    with timed(clock, "input"):
        verify()
        cpu = task_cpus()
        base = REC/f"results/R008-{name}"
        record, = (r for r in rows(HERE/"R008_jobs.tsv") if r["dataset"] == name)
        manifest = read(base/"manifest.json")
        lib = REC/"rank1.so"
        run = frozen(name, "seq")
        chk = run/"out"/WORKING/"high_sensitivity_checkpoint"
        if (digest(base/"manifest.json") != record["sha256"] or manifest["topk"] != 4
                or manifest["dataset"] != name or manifest["lib"] != digest(lib)
                or manifest["c"] != digest(HERE/"rescue_rank.c")
                or manifest["code"] != digest(search.__file__)
                or manifest["checkpoint"] != digest(chk/"manifest.json")):
            raise ValueError("Unverified R008 input")
        fn = search.bind(lib)
        ids = {v:i for i,v in enumerate((chk/"gene_names.txt").read_text().splitlines())}
        files = sorted((run/"input").iterdir())
        if len(files) != len(manifest["files"]):
            raise ValueError("Changed dataset")
        data = []
        for j, file in enumerate(files):
            meta = manifest["files"][f"block{j:03}.npz"]
            if file.name != meta["file"] or digest(file) != meta["input"]:
                raise ValueError("Input changed")
            data.append(search.SpeciesSequences.from_fasta(file, file.name))
        full = search.stack(data)
        if set(ids) != set(full.ids) or len(ids) != len(full.ids):
            raise ValueError("Sequence ID disagreement")
        query = sample(full)
        del full
        qids = np.array([ids[k] for k in query.ids], np.int32)
        chosen = np.zeros(len(ids), bool)
        chosen[qids] = True
        sizes = [int(d.lengths.sum()) for d in data]
        scale = len(ids)/len(qids)
    results = []
    for b, j, weight in targets(sizes):
        db = data[j]
        source = base / f"block{j:03}.npz"
        meta = manifest["files"][source.name]
        if digest(source) != meta["sha"]:
            raise ValueError("Changed R008 hits")
        tids = np.array([ids[k] for k in db.ids], np.int32)
        start = process_time()
        index = search.en.prepare_kmer_index(db, k=4, use_reduced_alphabet=False)
        a = process_time()
        seeds = search.select(fn, query, db, index, 1, cpu)
        c = process_time()
        del index
        q, t, rank, score, total = search.evaluate(query, db, seeds, cpu)
        end = process_time()
        out = dict(x=qids[q], y=tids[t], rank=(rank+1).astype(np.uint8),
                   score=score/np.sqrt(query.lengths[q].astype(np.float64)*db.lengths[t]),
                   support=seeds[q, rank, 1:])
        with np.load(source) as h:
            matched = compare(h, chosen, out)
        row = dict(bin=b, target=j, bin_size=weight, target_residues=sizes[j],
                   queries=len(qids), universe=len(ids), candidates=total, matched=matched,
                   index_cpu=a-start, rank_cpu=c-a, hmm_cpu=end-c,
                   **projections(weight, scale, a-start, c-a, end-c))
        results.append(row)
        print(row, flush=True)
    key = dict(ob="R145", qfo="R144", three="R146")[name]
    anchor, = (row for row in rows(HERE/"EXPERIMENTS.tsv") if row["id"] == key)
    ref = float(anchor["cpu_s"])
    summary = {k:sum(r[k] for r in results) for k in ("candidates", "matched",
               "estimated_index", "estimated_rank", "estimated_hmm", "estimated_cpu")}
    summary.update(control=key, control_cpu=ref, estimated_fraction=summary["estimated_cpu"]/ref)
    table(dest/"blocks.tsv", results)
    table(dest/"estimate.tsv", [summary])
    write(dest/"verified.json", dict(dataset=name, job=os.environ["SLURM_JOB_ID"], code=digest(__file__),
        parent=record["sha256"], cpus=cpu, clock=clock, files={f.name:digest(f) for f in dest.iterdir()}))


if __name__ == "__main__":
    probe(sys.argv[1], REC/"results"/sys.argv[2])
