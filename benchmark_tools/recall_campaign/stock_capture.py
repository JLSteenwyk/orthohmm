"""R836 numerical observer. Installed stock interpreter, no research imports."""
import hashlib
import json
from pathlib import Path
import runpy
from unittest.mock import patch

import numpy as np


def sha(a):
    return hashlib.sha256(np.ascontiguousarray(a)).hexdigest()


def archive(dest, name, **arrays):
    p = dest/(name+".npz")
    with p.open("xb") as handle:
        np.savez(handle,**arrays)
    # Preserve each completed boundary even if no end-to-end receipt follows.
    with p.with_suffix(".json").open("x") as f:
        json.dump({k:sha(v) for k,v in arrays.items()},f,sort_keys=True)


class Observer:
    def __init__(self, dest, search, database, score):
        self.dest = dest
        self.search = search
        self.database = database
        self.score = score
        self.blocks = 0

    def begin(self,store,gene_ids,sp,genes,masks,matrix,threshold,threads):
        if threshold!=1e-4 or threads!=4 or matrix!="BLOSUM62":
            raise ValueError("Unexpected production search")
        archive(self.dest,"requests",genes=genes,masks=masks,species=sp)
        result = self.search(store,gene_ids,sp,genes,masks,matrix,threshold,threads)
        (q,t,s),n = result
        archive(self.dest,"hits",query=q,target=t,score=s)
        print("observed",self.blocks,n,len(s),flush=True)
        return result

    def layout(self,*args,**kwargs):
        data = self.database(*args,**kwargs)
        batches,ids,db,sizes = data
        archive(self.dest,"layout",ids=ids,taxa=np.array([sp for _,sp in batches]),
                lengths=db.lengths,sizes=sizes)
        with (self.dest/"taxa.json").open("x") as handle:
            json.dump({int(sp):sha(batch.flat_sequences) for batch,sp in batches},handle)
        return data

    def block(self,query,db,matrix,threads,sizes,candidates):
        i = self.blocks
        self.blocks += 1
        if not i:
            with (self.dest/"query.json").open("x") as handle:
                json.dump(dict(residues=sha(query.flat_sequences),lengths=sha(query.lengths)),handle)
        archive(self.dest,f"input-{i}",pending=candidates)
        before = sha(candidates)
        result = self.score(query,db,matrix,threads,sizes,candidates)
        if (sha(candidates)!=before or result.candidate_count!=len(result.scores)
                or not np.array_equal(candidates[candidates>=0],result.target_indices)
                or not np.array_equal(np.nonzero(candidates>=0)[0],result.query_indices)):
            raise ValueError("Unexpected score layout")
        archive(self.dest,f"output-{i}",norm=result.scores,values=result.evalues)
        print("observed block",i,len(result.scores),int((result.evalues<1e-4).sum()),flush=True)
        return result


def run():
    from orthohmm import recovery_pipeline as rp
    from orthohmm.search import missing_taxa as mt

    path = Path.cwd()/"trace"
    path.mkdir()
    observer = Observer(path,rp.search,mt._database,mt._score)
    original = Path.cwd().parent/"stock_worker.py"
    if hashlib.sha256(original.read_bytes()).hexdigest()!=json.loads(
            (original.parent/"observer.json").read_text())["worker"]:
        raise ValueError("Worker changed")
    with patch.object(rp,"search",observer.begin),patch.object(mt,"_database",observer.layout), \
         patch.object(mt,"_score",observer.block):
        runpy.run_path(str(original),run_name="__main__")
    if not observer.blocks:
        raise ValueError("No observed blocks")


if __name__=="__main__":
    run()
