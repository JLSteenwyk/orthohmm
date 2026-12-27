"""Isolated R724 worker. Research replay only; CLI counters for cached work are NOT timings."""
from hashlib import sha256
import json
from pathlib import Path
import sys
from unittest.mock import patch

import numpy as np


class SavedHits:
    """Supply the original significant arrays and the corresponding original search totals."""

    def __init__(self, source):
        from orthohmm.accuracy import load_accuracy_checkpoint
        self.source = source
        self.names,self.sp,*self.hits = load_accuracy_checkpoint(
            source/"out/orthohmm_working_res/high_sensitivity_checkpoint")
        report = json.loads((source/"metrics.json").read_text())
        self.metadata = report["metadata"]
        self.candidate_count = report["counts"]["search_candidates"]
        self.scores = self.hits[-1]
        if (len(self.scores)!=report["counts"]["significant_hits"]
                or self.metadata["search_result_order"]!="canonical"):
            raise ValueError("Unmatched primary search")
        self.calls = 0
        self.collections = 0

    def load(self,files,inputs,output,cpu,matrix,**kwargs):
        if (self.calls or Path(inputs)!=self.source/"input" or matrix.value!=self.metadata["substitution_matrix"]
                or kwargs["evalue_threshold"]!=self.metadata["evalue_threshold"]
                or kwargs["kmer_k"]!=4 or kwargs["max_candidates_per_query"]!=100):
            raise ValueError("Wrong primary search settings")
        self.calls += 1
        return self

    def values(self):
        return (self,)

    def collect(self,source,threshold,ids,*,result_order):
        if (source is not self or threshold!=self.metadata["evalue_threshold"]
                or result_order!="canonical" or len(ids)!=len(self.names)
                or any(ids[g]!=i for i,g in enumerate(self.names))):
            raise ValueError("Wrong order or hit population")
        self.collections += 1
        return tuple(self.hits)


def partition(groups,size):
    y = np.full(size,-1,np.int32)
    total = 0
    for i,group in enumerate(groups):
        if not len(group):
            raise ValueError("Empty Leiden group")
        y[group] = i
        total += len(group)
    if total!=size or np.any(y<0):
        raise ValueError("Incomplete graph partition")
    return sha256(y).hexdigest()


def run(plan):
    import leidenalg._c_leiden as backend
    from orthohmm import orthohmm as app
    from orthohmm import phylogeny_pipeline as phy
    from orthohmm.search import engine
    if (sha256(Path(backend.__file__).read_bytes()).hexdigest()!=plan["stock"]
            or not Path(app.__file__).is_relative_to(sys.prefix)):
        raise ValueError("Not the stock installation")
    source = Path(plan["source"])
    saved = SavedHits(source)
    tmp = Path("out/orthohmm_working_res/orthohmm_edges_clustered.txt")
    load,leiden = phy._load_reusable_raw_trees, app.execute_leiden
    phases = iter(("initial","multipass","profile","pre_refine"))
    uses,passes = [],[]

    def raw(path):
        if path!=Path.cwd()/"out/orthohmm_phylogeny" or any(path.iterdir()) or uses:
            raise ValueError("Only unrooted gene trees may be reused")
        uses.append(str(path))
        return load(source/"out/orthohmm_phylogeny")

    def cluster(cpm,dest,edges,include_isolates,seed):
        if (include_isolates,seed,cpm)!=(True,4,.1) or edges.gene_names!=saved.names:
            raise ValueError("Different CPM, seed or gene order")
        leiden(cpm,dest,edges=edges,include_isolates=True,seed=seed)
        groups = app.read_index_clusters(tmp,saved.names)
        phase = next(phases)
        passes.append(dict(phase=phase,groups=len(groups),edges=len(edges),
                           membership=partition(groups,len(saved.names))))
        print("stock pass",passes[-1],flush=True)

    # Patch input adapters only. The clustering wrapper observes results without changing them.
    with patch.object(engine,"execute_builtin_search",saved.load), \
         patch.object(app,"_collect_search_hit_arrays",saved.collect), \
         patch.object(phy,"_load_reusable_raw_trees",raw), \
         patch.object(app,"execute_leiden",cluster):
        sys.argv = ["orthohmm",*plan["args"]]
        print("CHECKPOINT REPLAY; DO NOT TIME",flush=True)
        try:
            app.main()
        except SystemExit as ex:
            if ex.code not in (None,0):
                raise
    if (saved.calls!=1 or len(passes)!=4 or len(uses)!=int(plan["phy"])
            or saved.collections!=(1 if len(set(saved.sp))>=app.DEFAULT_COPY_SPLIT_MIN_DATASET_SPECIES else 2)):
        raise ValueError("Unexpected use of cached data")
    with Path("observed.json").open("x") as f:
        json.dump(dict(passes=passes,search_reads=saved.calls,hit_collections=saved.collections,
                       raw_tree_reads=len(uses),stock=plan["stock"]),f,sort_keys=True)


if __name__=="__main__":
    run(json.loads(Path("replay.json").read_text()))
