"""Isolate hit-order effects in refinement, holding the final graph fixed."""
import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path

import numpy as np

from orthohmm.accuracy import read_index_clusters, resolve_accuracy_profile
from orthohmm.externals import execute_leiden
from orthohmm.helpers import IndexedEdges, write_indexed_edges
from orthohmm.orthohmm import _expand_phylogeny_candidates
from orthohmm.refinement import refine_cluster_indices, resolve_refinement_profile
from profile_cli import digest, inputs, pin_cores


def load_edges(path, names):
    lookup = {name: i for i, name in enumerate(names)}
    if len(lookup) != len(names):
        raise ValueError("Repeated gene name")
    left, right, scores = [], [], []
    with path.open() as stream:
        for line in stream:
            a, b, score = line.split()
            left.append(lookup[a])
            right.append(lookup[b])
            scores.append(float(score))
    return IndexedEdges(names, np.array(left, np.int32), np.array(right, np.int32),
                        np.array(scores, np.float64))


def signature(hits):
    order = np.lexsort(hits[::-1])
    return [(v.dtype.str, hashlib.sha256(v[order].tobytes()).hexdigest()) for v in hits]


def canonical(hits, names, species, source, files):
    # Reconstruct the CLI's sorted filename-pair order without changing
    # the original order of hits inside any one directed comparison.
    ranks = {}
    owners = dict(zip(names, species, strict=True))
    for rank, filename in enumerate(sorted(files)):
        with (source/filename).open() as stream:
            for line in stream:
                if line.startswith(">"):
                    sid = owners.pop(line[1:].split()[0])
                    if ranks.setdefault(sid, rank) != rank:
                        raise ValueError("Species index shared across files")
    if owners or sorted(ranks) != list(range(len(files))) or len(set(ranks.values())) != len(files):
        raise ValueError("Input species mismatch")
    index = np.array([ranks[i] for i in range(len(files))], np.int32)[species]
    order = np.lexsort((index[hits[1]], index[hits[0]]))
    return [a[order] for a in hits]


def partition(groups, size):
    result = Counter(tuple(sorted(g)) for g in groups)
    if (not result or min(map(len, result)) == 0
            or sorted(g for group in groups for g in group) != list(range(size))):
        raise ValueError("Not a complete partition")
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dest", type=Path)
    parser.add_argument("graph", type=Path, help="OrthoHMM output root, not working directory")
    parser.add_argument("hits", nargs="+", type=Path)
    parser.add_argument("--canonical", type=Path, metavar="ARCHIVE",
                        help="Also replay the last input with stable filename-pair sorting")
    args = parser.parse_args()
    pin_cores(1)
    args.dest.mkdir()
    work = "orthohmm_working_res"
    scratch = args.dest/work
    scratch.mkdir()
    source = args.graph/work
    checkpoint = "high_sensitivity_checkpoint"
    cp = source/checkpoint
    names = (cp/"gene_names.txt").read_text().splitlines()
    species = np.load(cp/"gene_to_species.npy", allow_pickle=False)
    graph = load_edges(source/"orthohmm_edges.txt", names)
    write_indexed_edges(graph, str(args.dest))
    expected = digest(source/"orthohmm_edges.txt")
    if digest(scratch/"orthohmm_edges.txt") != expected:
        raise ValueError("Edge readback mismatch")
    seed = resolve_accuracy_profile("high_sensitivity").leiden_seed
    execute_leiden(0.1, str(args.dest), edges=graph, include_isolates=True, seed=seed)
    clustered = "orthohmm_edges_clustered.txt"
    clusters = read_index_clusters(str(scratch/clustered), names)
    partition(clusters, len(names))
    print("graph", expected, "seed", seed, "clusters", digest(scratch/clustered), flush=True)
    common = first = first_candidates = None
    folders = args.hits + ([args.hits[-1]] if args.canonical else [])
    for index, folder in enumerate(folders):
        other = folder/work/checkpoint
        if any(digest(other/key) != digest(cp/key) for key in ("gene_names.txt", "gene_to_species.npy")):
            raise ValueError("Changed gene IDs or species")
        hits = [np.load(other/f"hit_{name}.npy", mmap_mode="r")
                for name in ("queries", "targets", "scores")]
        sorted_pairs = index == len(args.hits)
        if sorted_pairs:
            source, files = inputs(args.canonical, len(np.unique(species)))
            hits = canonical(hits, names, species, source, files)
        row_hash = [hashlib.sha256(a.tobytes()).hexdigest() for a in hits]
        fingerprint = signature(hits)
        if common is None:
            common = fingerprint
        elif common != fingerprint:
            raise ValueError("Changed hit values or multiplicities")
        refined = refine_cluster_indices([list(g) for g in clusters], *hits,
            graph.sources, graph.targets, species, rbnh_scores=graph.weights,
            **resolve_refinement_profile("default"))
        observed = partition(refined, len(names))
        # Phylogeny overwrites the cluster file. Compare the separate
        # pre-tree checkpoint, never the final reconciled partition.
        stage = args.dest/f"stage-{index}"
        (stage/work).mkdir(parents=True)
        with (stage/work/clustered).open("x") as stream:
            for group in refined:
                stream.write(" ".join(sorted(names[g] for g in group)) + "\n")
        _expand_phylogeny_candidates(str(stage), names, species, hits, profile="satellite_v2")
        target = "phylogeny_candidate_superfamilies.txt"
        candidates = partition(read_index_clusters(str(stage/work/target), names), len(names))
        own = partition(read_index_clusters(str(folder/work/target), names), len(names))
        if first is None:
            first = observed
            first_candidates = candidates
        print(json.dumps(dict(input=str(folder), canonicalized=sorted_pairs, row_hash=row_hash,
                              same_graph=digest(folder/work/"orthohmm_edges.txt")==expected,
                              groups=len(observed), candidate_count=len(candidates),
                              only_replay=sum((candidates-own).values()),
                              only_archive=sum((own-candidates).values()),
                              candidates_lost=sum((first_candidates-candidates).values()),
                              candidates_added=sum((candidates-first_candidates).values()),
                              lost=sum((first-observed).values()), added=sum((observed-first).values()))),
              flush=True)


if __name__ == "__main__":
    main()
