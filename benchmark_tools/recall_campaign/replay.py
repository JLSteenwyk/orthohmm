"""R001: expose four production Leiden passes and profile hits, without reference data."""
import argparse
import os
from unittest.mock import patch

import numpy as np

from common import (DATASETS, REC, WORKING, digest, equivalent, frozen, labels, read,
                    read_groups, task_cpus, timed, verify, write)
from orthohmm import orthohmm as app
from orthohmm.accuracy import load_accuracy_checkpoint
from orthohmm.search import profile_expansion as pe


def replay(dataset, dest, trial=None):
    pins = verify()
    cpu = task_cpus()
    seq = frozen(dataset, "seq")
    run = frozen(dataset)
    metrics = read(seq / "metrics.json")
    counts, meta = metrics["counts"], metrics["metadata"]
    base, other = seq / "out" / WORKING, run / "out" / WORKING
    chk = base / "high_sensitivity_checkpoint"
    if (metrics["status"] != "complete" or meta["search_result_order"] != "canonical"
            or meta["leiden_seed"] != 4 or meta["cpm_resolution"] != .1
            or digest(chk / "manifest.json") != digest(other / chk.name / "manifest.json")):
        raise ValueError("Unmatched input checkpoints or CLI options")
    working = dest / WORKING
    working.mkdir(parents=True)
    timings, stages = {}, {}
    with timed(timings, "load"):
        names, sp, q, t, s = load_accuracy_checkpoint(chk)
        ids = {g: i for i, g in enumerate(names)}
        n = len(names)
        if n != len(ids) or n != counts["genes"]:
            raise ValueError("Identifier census")
        paths = [chk / "manifest.json", seq / "metrics.json", run / "metrics.json",
                 base / "orthohmm_edges_clustered.txt", seq / "out/orthohmm_orthogroups.txt"]
        provenance = {str(p.relative_to(seq.parents[3])): digest(p) for p in paths}
        if trial is not None:
            q,t,s = trial.hits(q,t,s,sp,provenance)

    def cluster(stage, edges):
        with timed(timings, stage):
            resolution=.1 if trial is None else trial.resolution
            app.execute_leiden(resolution, str(dest), edges=edges, include_isolates=True, seed=4)
            result = app.read_index_clusters(working / "orthohmm_edges_clustered.txt", names)
            save(stage, result, len(edges))
            return result

    def save(stage, groups, edges):
        vec = labels(groups, n)
        np.save(dest / f"{stage}.npy", vec, allow_pickle=False)
        stages[stage] = dict(groups=len(groups), edges=edges,
                             singletons=int((np.bincount(vec) == 1).sum()))
        return vec

    def edge_trace(stage, edges):
        np.savez(dest / f"{stage}.npz", x=edges.sources, y=edges.targets, weight=edges.weights)

    with timed(timings, "rbnh"):
        rb = app.build_rbnh_edges(names, sp, q, t, s,
                                  threshold_factor=1. if trial is None else trial.factor)
        edge_trace("rbnh", rb)
    first = cluster("initial", rb)
    with timed(timings, "first_singletons"):
        single = app.build_singleton_assignment_edges(names, first, q, t, s)
        edge_trace("first_singletons", single)
        multi = app.combine_edges(rb, single)
    del first
    seeds = cluster("multipass", multi)
    del multi
    original = pe.build_strict_profile_edges

    def trace(gene_names, clusters, hits, thresholds, *args, **kwargs):
        floors = np.full(len(clusters), np.inf)
        for i, value in thresholds.items():
            floors[i] = value
        np.savez(dest / "profile_hits.npz", gene=hits.gene_ids, profile=hits.profile_cluster_ids,
                 score=hits.scores, evalue=hits.evalues, floor=floors)
        return original(gene_names, clusters, hits, thresholds, *args, **kwargs)

    with timed(timings, "profiles"), patch.object(pe, "build_strict_profile_edges", trace):
        inputs = str(seq / "input")
        expansion = pe.expand_profiles(seeds, names, inputs, app.fetch_fasta_files(inputs),
                                       meta["substitution_matrix"], cpu, meta["evalue_threshold"], q, t, s)
        edge_trace("expansion", expansion.edges)
        combined = app.combine_edges(rb, expansion.edges)
    del seeds
    profile = cluster("profile", combined)
    with timed(timings, "last_singletons"):
        last = app.build_singleton_assignment_edges(names, profile, q, t, s)
        edge_trace("last_singletons", last)
        final = app.combine_edges(combined, last)
    del profile, combined
    pre = cluster("pre_refine", final)
    with timed(timings, "refine"):
        hits = ([], [], []) if len(set(sp)) >= app.DEFAULT_COPY_SPLIT_MIN_DATASET_SPECIES else (q, t, s)
        post = app.refine_cluster_indices(pre, *hits, final.sources, final.targets, sp,
                                          rbnh_scores=final.weights)
        actual = save("seq", post, len(final))
    observed = dict(high_sensitivity_rbnh_edges=len(rb), high_sensitivity_singleton_edges=len(single),
                    high_sensitivity_profiles=expansion.profiles_built,
                    high_sensitivity_profile_candidates=expansion.profile_candidates,
                    high_sensitivity_profile_hits=expansion.significant_profile_hits,
                    high_sensitivity_profile_edges=len(expansion.edges),
                    high_sensitivity_final_singleton_edges=len(last), network_edges=len(final))
    if trial is None and any(counts[k] != v for k, v in observed.items()):
        raise ValueError((observed, counts))
    expected = labels(read_groups(paths[-2], ids), n)
    materialized = labels(read_groups(paths[-1], ids, named=True), n)
    matches=np.array_equal(expected, actual) and equivalent(materialized, actual)
    if trial is None and not matches:
        raise ValueError("Replay failed to recover frozen sequence membership")
    if trial is not None:
        with timed(timings,"candidates"):
            with (working/"orthohmm_edges_clustered.txt").open("w") as stream:
                for family in post:
                    stream.write(" ".join(sorted(names[i] for i in family))+"\n")
            info=app._expand_phylogeny_candidates(str(dest),names,sp,(q,t,s),"satellite_v2")
            candidates=app.read_index_clusters(working/"orthohmm_edges_clustered.txt",names)
            save("candidate",candidates,info["merges"])
            provenance["trace"]=digest(info["merge_trace_sidecar"])
        del info,candidates
    files = {p.name: digest(p) for p in dest.glob("*.np*")}
    result = dict(dataset=dataset, job=os.environ["SLURM_JOB_ID"], cpus=cpu, genes=n,
                  pins=pins, inputs=provenance, counts=observed, stages=stages, times=timings,
                  membership_verified=matches, files=files, script=digest(__file__))
    if trial is not None:
        result["trial"]=vars(trial)
    write(dest / "replay.json", result)
    print(stages)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dataset", choices=DATASETS)
    parser.add_argument("run")
    args = parser.parse_args()
    replay(args.dataset, REC / "results" / args.run)
