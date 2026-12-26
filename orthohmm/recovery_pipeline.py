"""Run the second HMM search on a fixed pre-phylogeny partition."""
import os

import numba
import numpy as np

from .accuracy import read_index_clusters
from .family_recovery import RecoveryPlan, members, partition, representatives
from .reciprocal_cores import separate_cores
from .recovery_evidence import leaders
from .recovery_output import PhylogenyRecovery
from .search.missing_taxa import search


def read_labels(path, gene_names):
    return partition(read_index_clusters(path, gene_names), len(gene_names))


def _write_sequence_partition(path, labels, names):
    tmp = str(path) + ".recovery.tmp"
    try:
        with open(tmp, "w", encoding="utf-8") as out:
            for group in members(labels):
                out.write(" ".join(names[i] for i in group) + "\n")
        os.replace(tmp, path)
    finally:
        if os.path.exists(tmp):
            os.remove(tmp)


def recover_families(*, previous, sequence, cluster_path, gene_names, gene_ids,
                     sp, lengths, store, hits, matrix, threshold, threads,
                     phylogenetic, metrics):
    sp = np.asarray(sp, np.int32)
    lengths = np.asarray(lengths, np.int32)
    with metrics.stage("missing_taxon_search"):
        genes, masks = representatives(sequence, sp, lengths)
        old = numba.get_num_threads()
        try:
            numba.set_num_threads(min(threads, numba.config.NUMBA_NUM_THREADS))
            extra, count = search(store, gene_ids, sp, genes, masks, matrix, threshold, threads)
        finally:
            numba.set_num_threads(old)
    metrics.add_counts(recovery_representatives=len(genes), recovery_candidates=count,
                       recovery_significant_hits=len(extra[0]))
    with metrics.stage("family_recovery"):
        candidates = read_labels(cluster_path, gene_names) if phylogenetic else sequence
        h = leaders(sp, hits, extra)
        plan = RecoveryPlan.prepare(sp, previous, candidates, lengths, h, phylogenetic=phylogenetic)
        metrics.add_counts(recovery_family_links=len(plan.links.left), recovery_copy_links=len(plan.copies[0]))
        if phylogenetic:
            # Only whole families surviving reconciliation can be joined.
            return PhylogenyRecovery(plan, gene_ids)
        joined, isolated = plan.recover(sequence)
        final = separate_cores(joined, sp, h)
        count_joined = np.count_nonzero(np.bincount(joined))
        metrics.add_counts(
            recovery_reunited_copies=int(isolated.sum()),
            recovery_joins=int(len(np.bincount(sequence)) - count_joined),
            recovery_core_splits=int(np.count_nonzero(np.bincount(final)) - count_joined),
        )
        _write_sequence_partition(cluster_path, final, gene_names)
    return None
