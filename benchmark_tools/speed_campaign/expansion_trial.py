"""Replay expansion with different process counts; never an end-to-end time."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys
from unittest.mock import patch

from profile_cli import digest, expansion_evidence, pin_cores


def balanced(n):
    if n < 2 or n % 2:
        raise ValueError("Need an even CPU budget")
    return [n, n//2, n//2, n]


def edge_hashes(edges):
    return {k: sha256(getattr(edges, k).tobytes()).hexdigest()
            for k in ("sources", "targets", "weights")}


def trial(source, out, cores, workers):
    from orthohmm import accuracy
    from orthohmm.externals import execute_leiden
    from orthohmm.metrics import PipelineMetrics
    from orthohmm.search import profile_expansion as expansion

    if workers not in balanced(cores):
        raise ValueError("Unexpected worker count")
    out.mkdir()
    work = out/"orthohmm_working_res"
    work.mkdir()
    original = source/"out"/work.name
    manifest = json.loads((source/"manifest.json").read_text())
    counts = json.loads((source/"metrics.json").read_text())["counts"]
    expected = json.loads((source/"profile.json").read_text())["expansion"]
    if len(expected) != 2 or any(digest(source/"input"/name) != value
                                 for name, value in manifest["inputs"].items()):
        raise ValueError("Missing expansion fingerprints or changed FASTA")
    names, species, *hits = accuracy.load_accuracy_checkpoint(original/"high_sensitivity_checkpoint")

    def cluster(edges):
        execute_leiden(0.1, str(out), edges=edges, include_isolates=True, seed=4)
        return accuracy.read_index_clusters(str(work/"orthohmm_edges_clustered.txt"), names)

    graph = accuracy.build_rbnh_edges(names, species, *hits)
    singletons = accuracy.build_singleton_assignment_edges(names, cluster(graph), *hits)
    seeds = cluster(accuracy.combine_edges(graph, singletons))
    stages = out/"stages.json"
    build = expansion._execute_profile_build_tasks
    score = expansion._score_profile_pairs
    observed = []

    def record(*args, **kwargs):
        scores = score(*args, **kwargs)
        observed.append(expansion_evidence(args[6], scores))
        return scores

    def pool(tasks, task_count, cpu):
        if cpu != cores:
            raise ValueError("Unexpected CPU budget")
        with detail.stage("workers"):
            return build(tasks, task_count, workers)

    with PipelineMetrics(str(stages)) as timing, PipelineMetrics(str(out/"build.json")) as detail:
        with patch.object(expansion, "_execute_profile_build_tasks", pool), \
                patch.object(expansion, "_score_profile_pairs", record), timing.stage("expansion"):
            result = expansion.expand_profiles(seeds, names, str(source/"input"),
                                               list(manifest["inputs"]), "BLOSUM62", cores,
                                               1e-4, *hits)
    if observed != expected:
        raise ValueError("Expansion pairs or scores changed")
    sizes = dict(profile_edges=len(result.edges), profiles=result.profiles_built,
                 profile_candidates=result.profile_candidates, profile_hits=result.significant_profile_hits,
                 rbnh_edges=len(graph), singleton_edges=len(singletons))
    if any(counts["high_sensitivity_"+k] != v for k,v in sizes.items()):
        raise ValueError("Different expansion counts")
    receipt = dict(workers=workers, cores=cores, sizes=sizes, scores=observed,
                   edges=edge_hashes(result.edges), source=digest(Path(expansion.__file__)))
    (out/"result.json").write_text(json.dumps(receipt, indent=2))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("source", type=Path)
    p.add_argument("out", type=Path)
    p.add_argument("--cores", type=int, default=16)
    p.add_argument("--workers", type=int)
    args = p.parse_args()
    pin_cores(args.cores)
    if args.workers is not None:
        trial(args.source, args.out, args.cores, args.workers)
        return
    args.out.mkdir()
    edges = None
    for index, n in enumerate(balanced(args.cores)):
        out = args.out/str(index)
        subprocess.run([sys.executable, __file__, str(args.source), str(out),
                        "--cores", str(args.cores), "--workers", str(n)], check=True)
        result = json.loads((out/"result.json").read_text())
        if edges is not None and edges != result["edges"]:
            raise ValueError("Expansion edges changed")
        edges = result["edges"]
        print(n, *[json.loads((out/f).read_text())["stages"][stage] for f,stage in
                   (("stages.json","expansion"),("build.json","workers"))], flush=True)


if __name__ == "__main__":
    main()
