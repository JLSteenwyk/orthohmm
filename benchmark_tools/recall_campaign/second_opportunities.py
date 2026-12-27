"""R832: reconstruct the representative-by-taxon design, including failures to nominate."""
import os
from pathlib import Path
import shutil
import sys
from unittest.mock import patch

import numpy as np

import orthohmm.orthohmm as app
from orthohmm import family_recovery as families
from orthohmm.search import missing_taxa as mt
from orthohmm.search.sequences import SequenceStore
import leidenalg._c_leiden
from both_searches import index, verify_subset
from common import HERE, REC, digest, read, task_cpus, write
from reference import Dataset
from release_check import roster, verify_package
from report import table
from validation_register import records


def artifact(run, dataset, filename):
    item, = records("TRACE_inventory", experiment=run, dataset=dataset)
    folder = REC/"results"/f"{run}-{dataset}"
    doc = folder/item["receipt"]
    receipt = read(doc)
    key = receipt["trace"] if run == "R003" else receipt["files"][filename]
    if digest(doc) != item["sha256"] or digest(folder/filename) != key:
        raise ValueError("Changed trace")
    return folder/filename


def verified(run, dataset):
    item, = records(run+"_jobs", dataset=dataset)
    folder = REC/"results"/f"{run}-{dataset}"
    p = folder/"verified.json"
    ticket = read(p)
    if (digest(p)!=item["sha256"] or item["job"]!=str(ticket["job"]) or
            ticket["dataset"]!=dataset or
            any(digest(folder/k)!=v for k,v in ticket.get("files", {}).items())):
        raise ValueError(("Changed result", run, dataset))
    return folder, ticket, item["sha256"]


def database(d, groups, lengths):
    ref = roster()[d.name,"seq"]
    folder = REC/"confirmation"/f'{ref["experiment"]}-{d.name}-seq'
    if digest(folder/"verified.json") != ref["execution"]:
        raise ValueError("Changed production receipt")
    files = read(folder/"manifest.json")["inputs"]
    # R809 recorded flat target indices in the R708 input's original file order.
    if d.name=="qfo":
        from recovery_replay import ORIGINAL, PART, PATH, pipeline
        folder = ORIGINAL
        if not np.array_equal(pipeline.read_labels(PATH/PART,d.names),groups):
            raise ValueError("Representative order drift")
    source = folder/"input"
    names = app.fetch_fasta_files(str(source))
    if {f:digest(source/f) for f in names}!=files:
        raise ValueError("Inputs changed")
    store = SequenceStore.from_fasta_directory(str(source), names)
    all_ids, taxa = [], []
    for batch in store.species.values():
        ids = np.fromiter((d.ids[name] for name in batch.ids), np.int32)
        if not np.array_equal(lengths[ids],batch.lengths) or not np.all(d.sp[ids]==d.sp[ids[0]]):
            raise ValueError("Length or taxon mismatch")
        all_ids.append(ids)
        taxa.append(int(d.sp[ids[0]]))
    ids = np.concatenate(all_ids)
    if not np.array_equal(np.sort(ids),np.arange(d.n)) or sorted(taxa)!=list(range(int(d.sp.max())+1)):
        raise ValueError("Incomplete database")
    return store, ids, taxa


def scored(d, store, genes, masks):
    if d.name=="qfo":
        folder, _, stamp = verified("R809","native")
        parity, = records("R810_parity",dataset="qfo")
        if parity["native"]!=stamp or float(parity["threshold"])!=1e-4:
            raise ValueError("Different secondary matrix")
        for i in range(int(parity["blocks"])):
            yield tuple(np.load(folder/f"block-{i}-{key}.npy",mmap_mode="r")
                        for key in ("pending","eval","norm"))
    else:
        original, parts = mt._score, []
        def capture(*args):
            result = original(*args)
            parts.append((args[-1],result.evalues,result.scores))
            return result
        with patch.object(mt,"_score",capture):
            mt.search(store,d.ids,d.sp,genes,masks,"BLOSUM62",1e-4,task_cpus())
        yield from parts


def decode(block, ids, queries, taxa, masks, species):
    nominations, values, scores = block
    q, j = np.nonzero(nominations>=0)
    t = nominations[q,j]
    if (nominations.shape!=(len(queries),len(taxa)) or np.any(nominations < -1)
            or len(values)!=len(t) or len(scores)!=len(t) or np.any(t>=len(ids))
            or not np.all(np.isfinite(values)) or np.any(values<0) or not np.all(np.isfinite(scores))):
        raise ValueError("Wrong block")
    taxa = np.asarray(taxa)
    requested = (masks[:,taxa//64] & (np.uint64(1)<<(taxa%64).astype(np.uint64)))==0
    if not requested[q,j].all() or not np.array_equal(species[ids[t]],taxa[j]):
        raise ValueError("Not an eligible choice")
    # -1 means no proposal, not necessarily a requested search.
    choice = np.full(nominations.shape,-1,np.int32)
    choice[q,j] = ids[t]
    accepted = np.zeros(nominations.shape,bool)
    accepted[q,j] = values<1e-4
    return choice, accepted, requested.sum(axis=0), scores[values<1e-4]


def run(label):
    if task_cpus()!=2 or shutil.disk_usage(REC).free<220*2**30:
        raise ValueError("Resource constraints")
    build = read(HERE/"R540_frozen.json")
    verify_package(build)
    if Path(app.__file__).parent!=REC/build["build"]/"orthohmm":
        raise ValueError("Incorrect application")
    dest = REC/"results"/label
    dest.mkdir()
    d = Dataset(label.split("-")[1])
    ds = d.name
    pilot, meta, source = verified("R053",ds)
    ref, = records("R327_identity",dataset=ds)
    groups = np.load(artifact("R001",ds,"seq.npy"))
    lengths = np.load(artifact("R003",ds,"trace.npz"))["lengths"].astype(np.int32)
    store, ids, order = database(d,groups,lengths)
    genes, masks = families.representatives(groups,d.sp,lengths)
    table_shape = (len(genes),len(order))
    choice, accepted = np.full(table_shape,-1,np.int32), np.zeros(table_shape,bool)
    rows, extra = [], []
    left = 0
    expected = {s["taxon"]:s for s in meta["stats"]}
    for block in scored(d,store,genes,masks):
        taxa = order[left:left+block[0].shape[1]]
        chosen, yes, asks, scores = decode(block,ids,genes,taxa,masks,d.sp)
        choice[:,taxa], accepted[:,taxa] = chosen, yes
        q,j = np.nonzero(yes)
        extra.append((genes[q],chosen[q,j],scores))
        for col, taxon in enumerate(taxa):
            counts = dict(queries=int(asks[col]),n=int((chosen[:,col]>=0).sum()),hits=int(yes[:,col].sum()))
            if any(expected[taxon][k]!=v for k,v in counts.items()):
                raise ValueError(("Inconsistent target counts",taxon,counts,expected[taxon]))
            rows.append(dict(taxon=taxon,**counts))
        left += len(taxa)
    if left!=len(order) or len(rows)!=len(expected):
        raise ValueError("Not all taxa visited")
    q,t = (np.load(d.checkpoint/f"hit_{k}.npy",mmap_mode="r") for k in ("queries","targets"))
    first = index(q,t,d.n)
    first.sort()
    with np.load(pilot/"novel.npz") as archive:
        novel = verify_subset(d.n,first,tuple(np.concatenate(x) for x in zip(*extra)),
                              tuple(archive[k] for k in ("x","y","score")))
    summary = dict(queries=len(genes),targets=len(order),requests=sum(r["queries"] for r in rows),
                   tested=int((choice>=0).sum()),hits=int(accepted.sum()),novel=len(novel))
    if (ref["source"]!=source or ref["exact_scores"]!="True" or
            any(int(ref[k])!=summary[k] for k in ("tested","hits","novel"))):
        raise ValueError("Different from R327")
    runs = list(records("R712_recovery",dataset=ds))
    if len(runs)!=2 or {r["mode"] for r in runs}!={"seq","phy"}:
        raise ValueError("Missing mode")
    for r in runs:
        if int(r["second_hits"])!=summary["hits"] or int(r["second"])!=summary["tested"]:
            raise ValueError("Different from R712")
    np.savez(dest/"matrix.npz",genes=genes,choice=choice,accepted=accepted)
    table(dest/"targets.tsv",sorted(rows,key=lambda r:r["taxon"]))
    table(dest/"design.tsv",[summary])
    print(summary,flush=True)
    write(dest/"verified.json",dict(job=os.environ["SLURM_JOB_ID"],dataset=ds,script=digest(__file__),
          source=source, build=digest(HERE/"R540_frozen.json"), files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1])
