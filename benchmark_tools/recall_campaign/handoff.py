"""R779. Check order and score handoff; no inference or fresh primary search."""
import csv
from hashlib import sha256
from itertools import product
import multiprocessing
import os
from pathlib import Path
import sys

import numpy as np

from orthohmm import orthohmm as app
from orthohmm.recovery_evidence import leaders
from orthohmm.search import engine


def layout(names,store):
    ids = {name:i for i,name in enumerate(names)}
    files = sorted(store.species)
    species = np.full(len(ids),-1,np.int32)
    local = np.empty(len(ids),np.int32)
    for j,name in enumerate(files):
        genes = store.species[name].ids
        indices = np.fromiter((ids[g] for g in genes),np.int32)
        if len(set(genes))!=len(genes) or np.any(species[indices]!=-1):
            raise ValueError("Gene listed twice")
        species[indices] = j
        local[indices] = np.arange(len(genes))
    if np.any(species<0) or len(ids)!=len(names):
        raise ValueError("Missing or nonunique ID")
    return ids,species,local


def boundaries(species,nfiles,q,t,block=2**20):
    counts = np.zeros(nfiles*nfiles,np.int64)
    last = -1
    for i in range(0,len(q),block):
        sl = slice(i,i+block)
        keys = species[q[sl]] * nfiles + species[t[sl]]
        if keys[0]<last or np.any(keys[1:]<keys[:-1]):
            raise ValueError("Noncanonical pair order")
        counts += np.bincount(keys,minlength=len(counts))
        last = keys[-1]
    return np.r_[0,np.cumsum(counts)]


def reconstruct(store,names,hits,matrix,gate):
    q,t,s = hits
    files = sorted(store.species)
    ids,species,local = layout(names,store)
    starts = boundaries(species,len(files),q,t)
    pairs = {}
    for j,(left,right) in enumerate(product(files,repeat=2)):
        a,b = store.species[left],store.species[right]
        sl = slice(starts[j],starts[j+1])
        x,y = local[q[sl]],local[t[sl]]
        den = np.sqrt(a.lengths[x].astype(float)*b.lengths[y])
        raw = np.rint(s[sl]*den).astype(np.int32)
        if not np.array_equal(raw/den,s[sl]):
            raise ValueError("Not an exact normalized score")
        p = engine.batch_estimate_evalues(raw,a.lengths[x],int(b.lengths.sum()),
                                          *engine.get_ka_params(matrix))
        if not np.all(p<gate):
            raise ValueError("Unqualified primary hit")
        # Number before filtering is unknown per batch. Do not infer a search cost.
        pairs[left,right] = engine.IndexedSpeciesPairResults(left,right,y,x,p,s[sl].copy(),None)
    return ids,pairs


def deliver(batch):
    return batch,str(Path(engine.__file__).resolve())


def receive(items,expected):
    pairs,ids = {},{}
    for (row,genes),source in items:
        key = row.query_species,row.target_species
        if key in pairs or source!=expected or (key[0]==key[1])!=(genes is not None):
            raise ValueError("Wrong batch source or order inventory")
        pairs[key] = row
        if genes is not None:
            ids[key[0]] = genes
    if set(pairs)!=set(product(ids,repeat=2)):
        raise ValueError("Incomplete delivery")
    return engine.IndexedSearchResults(pairs,ids)


def shuffled(pairs,labels,workers):
    keys = list(pairs)
    np.random.default_rng(779).shuffle(keys)
    batches = ((pairs[a,b],labels[a] if a==b else None) for a,b in keys)
    with multiprocessing.get_context("spawn").Pool(workers) as pool:
        return receive(pool.imap_unordered(deliver,batches,chunksize=1),str(Path(engine.__file__).resolve()))


def run(label):
    from common import REC,digest,read,timed,task_cpus,write
    from report import table
    from overlap_probe import identify
    import retry_readback as retry

    dest = REC/"results"/label
    dest.mkdir()
    clock = {}
    with timed(clock,"checkpoints"):
        root = REC/read(REC/"release01.json")["build"]
        sys.path.insert(0,str(root))
        if (Path(engine.__file__).resolve()!=root/"orthohmm/search/engine.py" or
                task_cpus()!=4 or os.environ.get("NUMBA_NUM_THREADS")!="1"):
            raise ValueError("Unexpected execution environment")
        saved = {}
        for tag in ("R767","R768d","R771"):
            path = REC/"results"/(tag+"-qfo")
            receipt = read(path/"verified.json")
            if any(digest(path/k)!=v for k,v in receipt["files"].items()):
                raise ValueError("Different probe file")
            saved[tag] = digest(path/"verified.json")
        if retry.check()!=read(REC/"results/R767-qfo/verified.json")["result"]:
            raise ValueError("Different hit checkpoint")
        with (REC/"results/R771-qfo/ranking.tsv").open() as handle:
            reference, = csv.DictReader(handle,delimiter="\t")
        probe = REC/"results/R768d-qfo"
        overlap = read(probe/"overlap.json")
        extra = tuple(np.load(probe/(k+".npy"),allow_pickle=False) for k in ("q","t","s"))
        names,sp,*hits = retry.prior.load_accuracy_checkpoint(retry.CHECK)
        if (identify(hits)!=overlap["primary"] or identify(extra)!=overlap["supplement"] or
                int(reference["duplicates"])!=overlap["same"]):
            raise ValueError("Different hit arrays")
        source = str(retry.ROOT/"input")
        store = engine.SequenceStore.from_fasta_directory(source,app.fetch_fasta_files(source))
        config = read(retry.ROOT/"metrics.json")["metadata"]
        gate = config["evalue_threshold"]
        if config["search_result_order"]!="canonical":
            raise ValueError("Not the canonical CLI")
    with timed(clock,"reconstruct"):
        ids,pairs = reconstruct(store,names,hits,config["substitution_matrix"],gate)
        labels = {name:batch.ids for name,batch in store.species.items()}
        del hits,store
    output = []
    for mode in ("sorted","reverse","pool"):
        with timed(clock,mode):
            if mode=="pool":
                search = shuffled(pairs,labels,task_cpus()-1)
            else:
                batches = pairs if mode=="sorted" else {k:pairs[k] for k in reversed(pairs)}
                search = engine.IndexedSearchResults(batches,labels)
            order = np.asarray([i for i,_ in sorted(enumerate(search.pair_results),key=lambda x:x[1])],
                               dtype="<i8")
            observed = app._collect_search_hit_arrays(search,gate,ids,result_order="canonical")
            del search
            if not all(v.flags.writeable for v in observed) or identify(observed)!=overlap["primary"]:
                raise ValueError("Changed primary hits after collection")
            ranks = leaders(sp,observed,extra)
            ties = int((ranks.score==ranks.runner_up).sum())
            if (identify(ranks)!=reference["digests"] or len(ranks.target)!=int(reference["ranked"])
                    or ties!=int(reference["ties"]) or identify(extra)!=overlap["supplement"]
                    or identify(observed)!=overlap["primary"]):
                raise ValueError("Changed ranking")
            item = dict(order=mode,arrival=sha256(order).hexdigest(),batches=len(order),genes=len(ids),
                        hits=len(observed[0]),ranks=len(ranks.target),ties=ties,primary=overlap["primary"],
                        winners=reference["digests"],**saved)
            output.append(item)
            print(mode,len(order),len(observed[0]),len(ranks.target),ties,flush=True)
            del ranks,observed
    if len({r["arrival"] for r in output})!=len(output):
        raise ValueError("Did not exercise three arrival orders")
    table(dest/"orders.tsv",output)
    write(dest/"verified.json",dict(dataset=label.split("-")[1],job=os.environ["SLURM_JOB_ID"],
          script=digest(__file__),clock=clock,files={"orders.tsv":digest(dest/"orders.tsv")}))


if __name__=="__main__":
    run(sys.argv[1])
